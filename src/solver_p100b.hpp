#pragma once
#include "solver_p97.hpp"

namespace rnanvil::p100b {
using namespace vquota;

struct Search : Context {
    using Context::Context;
    struct Group {
        double low;
        vector<string> variants;
    };
    struct Helix {
        vector<int> positions,flanks;
        vector<Group> groups;
        vector<string> learned;
        std::unordered_set<string> patterns;
        bool expanded=false;
        string extract(const string& s) const {
            string t;
            for (int i:positions) t+=s[i];
            return t;
        }
        void apply(string& s,const string& t) const {
            for (size_t k=0;k<positions.size();++k) s[positions[k]]=t[k];
        }
    };
    struct Proposal {
        double score;
        string s;
        const char* stage;
    };
    vector<Helix> library;
    vector<Point> elite;
    vector<Proposal> batch;
    std::unordered_set<string> generated;
    vector<Structure*> rivals;
    double minimum=1e9;

    // Learn independent local decoys as well as the whole MFE. Common
    // closing pairs partition the symmetric difference into loop regions.
    void components(const Point& x) {
        struct Arc { int i,j; bool add; };
        std::map<int,vector<Arc>> regions;
        vector<int> stack={-1};
        for (int i=0;i<p.n;++i) {
            int a=g.pt0[i],b=x.pt[i];
            if (a==b) {
                if (a>i) stack.push_back(i);
                else if (a>=0) stack.pop_back();
                continue;
            }
            if (a>i) regions[stack.back()].push_back({i,a,false});
            if (b>i) regions[stack.back()].push_back({i,b,true});
        }
        vector<vector<Arc>> parts;
        for (auto& entry:regions) {
            int last=-1;
            for (auto arc:entry.second) {
                if (arc.i>last) parts.emplace_back();
                parts.back().push_back(arc);
                last=std::max(last,arc.j);
            }
        }
        std::sort(parts.begin(),parts.end(),[](auto& a,auto& b){return a.size()<b.size();});
        for (size_t k=0;k<parts.size() && k<8;++k) {
            string s=target.st;
            for (auto a:parts[k]) if (!a.add) s[a.i]=s[a.j]='.';
            for (auto a:parts[k]) if (a.add) { s[a.i]='('; s[a.j]=')'; }
            if (s!=x.pred) remember(s);
        }
    }
    void learn(const Point& x) {
        if (x.s.empty()) return;
        components(x);
        minimum=std::min(minimum,energy(x.s,target));
        for (auto& old:elite) if (distance(old.s,x.s)<4 && old.cost()<=x.cost()) return;
        elite.erase(std::remove_if(elite.begin(),elite.end(),[&](auto& old){
            return distance(old.s,x.s)<4;
        }),elite.end());
        if (elite.size()==16 && x.cost()>=elite.back().cost()) return;
        elite.push_back(x);
        std::sort(elite.begin(),elite.end(),[](auto& a,auto& b){return a.cost()<b.cost();});
        if (elite.size()>16) elite.pop_back();
        for (auto& h:library) {
            if (!std::all_of(h.positions.begin(),h.positions.end(),
                [&](int i){return x.pt[i]==g.pt0[i];})) continue;
            string t=h.extract(x.s);
            if (std::find(h.learned.begin(),h.learned.end(),t)==h.learned.end()) {
                if (h.learned.size()>=24) h.learned.erase(h.learned.begin());
                h.learned.push_back(t);
            }
        }
    }
    void setup() {
        capacity=280+g.stems.size();
        cacheMargins=p.folder=="Vienna" || p.folder=="Vienna2";
        for (auto& stem:g.stems) {
            library.emplace_back();
            auto& h=library.back();
            string del=target.st;
            for (auto [i,j]:stem.pairs) {
                h.positions.push_back(i); h.positions.push_back(j);
                del[i]=del[j]='.';
            }
            remember(del,true);
            auto [i,j]=stem.pairs.front();
            auto [a,b]=stem.pairs.back();
            std::set<int> flank={i-1,j+1,a+1,b-1};
            if (b-a==5) { flank.insert(a+2); flank.insert(a+3); }
            for (int k:flank) if (k>=0 && k<p.n && g.pt0[k]<0 && !p.locked[k]) {
                h.flanks.push_back(k); h.positions.push_back(k);
            }
        }
    }

    // Enumerate short helix patterns and their mismatch/dangle assignments.
    // Longer stems start with strong patterns, then expand around elites.
    void expand(int id,const string& base,double until,bool all) {
        auto& h=library[id];
        auto& stem=g.stems[id].pairs;
        int L=stem.size();
        int count=all?(L<=3?int(std::pow(6,L)):80):std::min(32,1<<std::min(5,L));
        for (int k=-1;k<count && now_sec()<until && !done();++k) {
            string y=base,pattern;
            int index=k;
            for (int t=0;t<L;++t) {
                int i=stem[t].first;
                if (k>=0) {
                    int c=all?index%6:index%2;
                    index/=all?6:2;
                    if (all && L>3) c=rand01()<.4?rng()%6:code(base,i);
                    if (!all && L>5 && k>1) c=rng()%2;
                    put(y,i,c);
                }
                pattern+=char(code(y,i));
            }
            if (!h.patterns.insert(pattern).second) continue;
            vector<std::pair<double,string>> scores;
            int combos=1<<(2*h.flanks.size());
            for (int t=0;t<std::min(512,combos);++t) {
                if (t%32==0 && (done() || now_sec()>=until)) break;
                int z=combos<=512?t:rng()%combos;
                for (int i:h.flanks) { y[i]="ACGU"[z%4]; z/=4; }
                scores.emplace_back(energy(y,target),h.extract(y));
            }
            if (scores.empty()) break;
            std::sort(scores.begin(),scores.end());
            Group group{scores.front().first,{}};
            for (auto& [e,t]:scores) {
                if (group.variants.size()>=40 || e>group.low+3.) break;
                if (group.variants.size()<20 || rand01()<(e<=group.low+1.5?.35:.06))
                    group.variants.push_back(t);
            }
            h.groups.push_back(std::move(group));
        }
        std::sort(h.groups.begin(),h.groups.end(),[](auto& a,auto& b){return a.low<b.low;});
        h.expanded=all;
    }
    void apply(string& y,int id,bool memory) {
        auto& h=library[id];
        if (memory && !h.learned.empty()) { h.apply(y,pick(h.learned)); return; }
        if (h.groups.empty()) return;
        vector<double> w;
        for (auto& group:h.groups) w.push_back(std::exp((h.groups[0].low-group.low)/.75));
        auto& v=h.groups[std::discrete_distribution<int>(w.begin(),w.end())(rng)].variants;
        double r=rand01();
        h.apply(y,v[size_t(r*r*v.size())]);
    }

    void emit(const Point& cur,string s,const char* stage,double ceiling) {
        if (done() || s==cur.s || seen.count(s)) return;
        if (!legal(s)) {
            Mask m(p.n);
            protect_edits(m,cur.s,s);
            if (!project(s,m) || seen.count(s)) return;
        }
        if (!generated.insert(s).second) return;
        double et=energy(s,target), penalty=.008*std::max(0.,et-minimum)+.07*rand01();
        double bound=-.6;
        for (auto r:rivals) {
            bound=std::max(bound,diff(s,et,*r));
            if (bound+penalty>ceiling) return;
        }
        batch.push_back({bound+penalty,std::move(s),stage});
    }

    void block(string& s,int id,int rep) {
        auto& h=g.stems[id].pairs;
        int n=h.size();
        int len=n<2?1:2+rng()%std::min(5,n-1);
        int pos=rng()%(n-len+1);
        vector<int> kinds;
        for (int k=0;k<len;++k) kinds.push_back(code(s,h[pos+k].first)/2);
        std::shuffle(kinds.begin(),kinds.end(),rng);
        int side=rng()%2;
        for (int k=0;k<len;++k) {
            int i=h[pos+k].first,kind=kinds[k];
            switch (rep%6) {
            case 0: kind=k%2; break;
            case 1: kind=(k+1)%3; break;
            case 2: kind=k%3==2?1:2; break;
            case 3: kind=0; break;
            }
            put(s,i,2*kind+(kind==2?side:(side+k)%2));
        }
    }
    void proposals(const Point& cur,double temp,int step) {
        batch.clear(); generated.clear();
        rivals=active(cur,40,12);
        int recent=0;
        for (auto it=bank.rbegin();it!=bank.rend() && recent<7;++it,++recent)
            if (std::find(rivals.begin(),rivals.end(),&*it)==rivals.end()) rivals.push_back(&*it);
        auto m=neighborhood(cur);
        double cap=cur.gap+std::max(.8,2.5*temp);
        vector<double> weights;
        vector<int> ids;
        vector<std::pair<int,int>> links;
        for (int i=0;i<p.n;++i) if (cur.pt[i]>i && cur.pt[i]!=g.pt0[i]) {
            int a=g.pair_to_stem[i],b=g.pair_to_stem[cur.pt[i]];
            if (a>=0 && b>=0 && a!=b) links.emplace_back(a,b);
        }
        for (auto& h:library) {
            double w=.25;
            for (int i:h.positions) w+=(cur.pt[i]!=g.pt0[i]?3.:.2*m[left(i)]);
            ids.push_back(weights.size());
            weights.push_back(w*(.7+rand01()));
        }
        std::sort(ids.begin(),ids.end(),[&](int a,int b){return weights[a]>weights[b];});
        std::discrete_distribution<int> choose(weights.begin(),weights.end());
        for (int k=0;k<std::min<int>(6,ids.size());++k) {
            int id=ids[k];
            auto& h=library[id];
            if (h.groups.empty() || (step%15==0 && !h.expanded && k==0))
                expand(id,cur.s,std::min(end,now_sec()+.025),true);
            for (int t=0;t<std::min<int>(4,h.groups.size());++t) {
                auto& v=h.groups[t].variants;
                for (int z=0;z<std::min<int>(4,v.size());++z) {
                    string s=cur.s; h.apply(s,v[z]);
                    emit(cur,s,"p100b_tmpl",cap);
                }
            }
            for (int rep=0;rep<18;++rep) {
                string s=cur.s;
                block(s,id,rep);
                emit(cur,s,"p100b_helix",cap);
            }
        }
        for (int rep=0;rep<90 && !ids.empty() && !done();++rep) {
            string s=cur.s;
            int a=choose(rng),b=choose(rng);
            if (!links.empty() && rand01()<.6) std::tie(a,b)=pick(links);
            apply(s,a,rep%2);
            if (rep%3) apply(s,b,rand01()<.6);
            if (rep%10==0) {
                int c=choose(rng);
                library[c].apply(s,library[c].extract(pick(elite).s));
            }
            emit(cur,s,"p100b_tmpl",cap);
        }
        // Combine closing pairs with internal mismatches, tetraloops, and
        // flanking dangles. Include changes to child helices at junctions.
        vector<int> hot;
        for (size_t k=0;k<motifs.size();++k) {
            auto& lm=motifs[k];
            if (m[lm.i] || (lm.p>=0 && m[lm.p]) ||
                std::any_of(lm.flank_pos.begin(),lm.flank_pos.end(),[&](int i){return m[i];}) ||
                std::any_of(lm.child_lefts.begin(),lm.child_lefts.end(),[&](int i){return m[i];}))
                hot.push_back(k);
        }
        if (!motifs.empty()) hot.push_back(rng()%motifs.size());
        if (!hot.empty()) {
            auto& lm=motifs[pick(hot)];
            vector<string> trials;
            std::unordered_set<string> local;
            generate_motif_candidates(cur.s,lm,p,g,qb,quota.free_pl,donor,true,trials,local);
            std::shuffle(trials.begin(),trials.end(),rng);
            for (size_t t=0;t<trials.size() && t<200;++t) emit(cur,trials[t],"p100b_polish",cap);
            for (int r=0;r<32;++r) {
                auto& l=motifs[pick(hot)];
                string s=cur.s;
                apply_loop_motif_boost(s,l,p,g,qb,quota.free_pl,donor,true,rng);
                int i=l.child_lefts.empty()?l.i:pick(l.child_lefts);
                int j=g.pt0[i];
                put(s,i,pick(domain[i]));
                for (int pos:{i-1,j+1}) if (pos>=0 && pos<p.n && g.pt0[pos]<0)
                    put(s,pos,rng()%2?0:2);
                emit(cur,s,"p100b_polish",cap);
            }
        }
        for (int i:units) if (m[i] || rand01()<.06) {
            for (int c:domain[i]) {
                string s=cur.s; put(s,i,c);
                emit(cur,s,"p100b_polish",cap);
            }
            if (g.pt0[i]<0 || pairs.empty()) continue;
            for (int k=0;k<5;++k) {
                int j=pick(pairs);
                string s=cur.s;
                if (put(s,i,code(cur.s,j)) && put(s,j,code(cur.s,i))) emit(cur,s,"p100b_helix",cap);
            }
        }
    }
    vector<Proposal> shortlist() {
        std::sort(batch.begin(),batch.end(),[](auto& a,auto& b){return a.score<b.score;});
        if (batch.size()>64) batch.resize(64);
        vector<Proposal> result;
        for (auto& y:batch) {
            if (std::all_of(result.begin(),result.end(),[&](auto& x){return distance(x.s,y.s)>=3;}))
                result.push_back(y);
            if (result.size()==5) break;
        }
        while (!batch.empty() && result.size()<7) {
            double r=rand01();
            int i=r*r*std::min<size_t>(40,batch.size());
            if (std::none_of(result.begin(),result.end(),[&](auto& x){return x.s==batch[i].s;}))
                result.push_back(batch[i]);
            batch.erase(batch.begin()+i);
        }
        return result;
    }
    void run(vector<string> seeds,bool polish) {
        setup();
        if (!out.seq.empty()) seeds.insert(seeds.begin(),out.seq);
        if (!polish) for (int v=0;v<4;++v) seeds.push_back(opening(v));
        for (auto s:seeds) if (!done() && prepare(s)) learn(fold(s,"p100b_helix"));
        if (elite.empty() || units.empty() || done()) return;
        double until=now_sec()+.06*(end-now_sec());
        for (size_t i=0;i<library.size() && !done();++i)
            expand(i,elite[0].s,std::min(until,now_sec()+.025),false);
        Point cur=elite.front();
        double low=cur.cost();
        int stale=0;
        for (int step=1;!done();++step) {
            double temp=.045+std::min(.60,stale*.014);
            proposals(cur,temp,step);
            vector<Point> choices;
            for (auto& trial:shortlist()) {
                if (done()) return;
                auto x=fold(trial.s,trial.stage);
                if (x.s.empty()) continue;
                learn(x); choices.push_back(x);
            }
            if (!choices.empty()) {
                std::sort(choices.begin(),choices.end(),[](auto& a,auto& b){return a.cost()<b.cost();});
                auto& next=choices[rand01()<.12?rng()%std::min<size_t>(3,choices.size()):0];
                if (next.cost()<=cur.cost() || rand01()<std::exp((cur.cost()-next.cost())/temp)) cur=next;
            }
            if (cur.cost()<low) { low=cur.cost(); stale=0; } else ++stale;
            if (stale>=45 || step%150==0 || choices.empty()) {
                cur=rand01()<.25?pick(elite):elite.front();
                string y=cur.s;
                for (int t=0;t<2+step%5;++t) {
                    if (!library.empty() && rand01()<.75) apply(y,rng()%library.size(),rand01()<.5);
                    else { int i=pick(units); put(y,i,pick(domain[i])); }
                }
                if (prepare(y)) {
                    auto x=fold(y,"p100b_tmpl");
                    if (!x.s.empty()) { learn(x); cur=x; }
                }
                low=cur.cost(); stale=0;
            }
        }
    }
};

inline void solve_p100b(const Puzzle& pz,const TargetGraph& g,EngineHub& hub,double deadline,
                        std::atomic<bool>& stop_flag,int worker_id,int seed,SolveOutcome& out,
                        const vector<string>& init_seqs={},bool polish_only=false) {
    if (!supported(pz,hub,true) || stop_flag.load() || now_sec()>=deadline) return;
    Search(pz,g,hub,deadline,stop_flag,worker_id,seed,out).run(init_seqs,polish_only);
}
} // namespace rnanvil::p100b
