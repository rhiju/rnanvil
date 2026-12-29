// Derivative work of Autokit inv_rna solver_c (solver_c_warm.py),
// MIT License, Copyright (c) 2026 Amit Kohli.
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
// of the Software, and to permit persons to whom the Software is furnished to do
// so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.
#pragma once
#include "solver_inv_de.hpp"
#include <memory>

namespace rnanvil::inv_c {
namespace detail {
using inv_de::detail::Seq;
using inv_de::detail::Ids;
using inv_de::detail::Weights;
using inv_de::detail::Mask;
using inv_de::detail::Word;
using inv_de::detail::State;
using inv_de::detail::Batch;
using Base = inv_de::detail::Search;

struct Record : State {
    Weights bad;
    Ids hot, missing;
    int gc;
};
using Parent = std::shared_ptr<const Record>;
using Archive = std::vector<Parent>;
struct Walker {
    Parent current, anchor;
    double weight = 0, temperature = 0, best = 1e30;
    int stale = 0, age = 0, failed = 0;
    Ids area;
    std::vector<std::tuple<double,int,int>> queue;
};

struct Patch {
    Seq start, target;
    Ids mapping, real;
};

// Share the single-state solver infrastructure for domains, quotas, projected
// rival energies, scratch buffers and the full-strand exact certification gate.
struct Solver : Base {
    using Base::Base;
    static constexpr double weights[] = {.04,.12,.25,.5,.9,1.5};
    static constexpr double temperatures[] = {0,.07,.18,.38,.72,1.15};
    static constexpr int radii[] = {1,2,2,3,4,6};
    static constexpr double repair_weights[] = {.12,.2,.1,.25,.15,.08};
    Archive archive;
    std::vector<Walker> pop;
    Walker replicas[6];
    Parent anchor;
    std::vector<Ids> adjacent, family, memberships;
    std::set<Ids> known;
    size_t fixed = 0;
    Ids parent, attempts;
    Mask site;
    int serial = 0;
    std::unordered_set<Seq> patches;
    std::deque<std::pair<Ids,Parent>> inherited;

    template<class T> void shuffle(std::vector<T>& v) { std::shuffle(v.begin(),v.end(),rng.gen); }
    Mask mask(const Ids& ids) const {
        Mask result(units.size());
        for (int u : ids) result[u] = 1;
        return result;
    }
    Ids area(Ids list, int radius, int limit = 100) {
        auto used = mask(list);
        int begin = 0;
        while (radius-- && begin < int(list.size()) && int(list.size()) < limit) {
            int end = list.size();
            Ids next;
            for (; begin < end; ++begin) for (int v : adjacent[list[begin]]) {
                if (!used[v]) next.push_back(v);
                used[v] = 1;
            }
            shuffle(next);
            for (int v : next) if (int(list.size()) < limit) list.push_back(v);
        }
        list.erase(std::remove_if(list.begin(),list.end(),[&](int u){return units[u].size < 2;}),list.end());
        return list;
    }
    void add_group(Ids ids, bool permanent = true) {
        ids.erase(std::remove_if(ids.begin(),ids.end(),[&](int u){return units[u].size < 2;}),ids.end());
        std::sort(ids.begin(),ids.end());
        ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
        if (ids.size()<2 || ids.size()>64 || known.count(ids)) return;
        if (permanent) known.insert(ids);
        for (int u : ids) memberships[u].push_back(family.size());
        family.push_back(std::move(ids));
    }
    void build_groups() {
        adjacent.resize(units.size());
        memberships.resize(units.size());
        attempts.resize(m);
        parent.assign(m,-1);
        site.resize(units.size());
        for (int i : p.states[0].site_raw) if (i>=0 && i<p.n) site[at[i]]=1;
        for (int i=1; i<p.n; ++i) {
            int u=at[i-1], v=at[i];
            if (u==v) continue;
            adjacent[u].push_back(v);
            adjacent[v].push_back(u);
            add_group({u,v});
        }
        for (auto& l : loops) {
            Ids group=l.units;
            group.insert(group.end(),l.deps.begin(),l.deps.end());
            add_group(group);
            if (group.size()>12) for (int j=0;j<int(group.size());j+=6)
                add_group(Ids(group.begin()+j,group.begin()+std::min(j+10,int(group.size()))));
        }
        for (auto& stem : stems) {
            add_group(stem);
            int len=stem.size();
            for (int w : {2,3,5}) for (int k=0;k+w<=len;++k)
                add_group(Ids(stem.begin()+k,stem.begin()+k+w));
            for (int k : {0,std::max(0,len-2)})
                add_group(area(Ids(stem.begin()+k,stem.begin()+std::min(len,k+2)),1));
        }
        for (int u=0;u<m;++u) {
            auto& t=units[u];
            for (int child : g.children[t.i+1]) parent[at[child]]=u;
            if (t.j-t.i<=90) add_group(Ids(at.begin()+t.i,at.begin()+t.j+1));
        }
        fixed=family.size();
    }

    // Rank compensating edits by target energy, stem fragility and inheritance.
    // Never relax keep, including when repairing a run spanning the boundary.
    bool balance(Seq& s, const Ids& keep = {}, const Seq* donor = nullptr, bool initial = false) {
        Mask frozen=mask(keep);
        auto c=counts(s);
        while (int before=debt(c)) {
            if (done()) return false;
            std::vector<std::pair<double,int>> order;
            for (int u=0;u<m;++u) if (!frozen[u] && units[u].size>1) {
                double len=stems[owner[u]].size();
                order.emplace_back(2/(len+.25)+rng.uniform()*(initial?.45:.9),u);
            }
            std::sort(order.begin(),order.end());
            int pick=-1, tried=0;
            double best=1e30;
            Word chosen{};
            for (auto [priority,u] : order) {
                auto& t=units[u];
                Word old=t.read(s);
                for (int k=0;k<t.size;++k) {
                    Word w=t.words[k];
                    auto next=c;
                    --next[old.kind]; ++next[w.kind];
                    if (debt(next)>=before || next[old.kind]<bounds.lo[old.kind]) continue;
                    t.put(s,w);
                    double score=energy(s,target)+1.6/(stems[owner[u]].size()+.25)
                        +.12*(w.kind==2)+rng.uniform()*(initial?.3:.5)
                        -.35*(donor && same(t.read(*donor),w));
                    t.put(s,old);
                    if (score<best) { best=score; pick=u; chosen=w; }
                    ++tried;
                }
                if (tried>=(initial?52:20)) break;
            }
            if (pick<0) return false;
            --c[units[pick].read(s).kind]; ++c[chosen.kind];
            units[pick].put(s,chosen);
        }
        return !runs(s) || repair(s,frozen);
    }

    void draw(Seq& s, int u, bool same_kind=false, bool flip=false) {
        auto& t=units[u];
        if (t.size<2) return;
        Word old=t.read(s), rev{old.b,old.a,old.kind};
        if (u<m && (same_kind || flip) && allowed(t,rev)) { t.put(s,rev); return; }
        Weights w(t.size);
        for (int k=0;k<t.size;++k) {
            auto a=t.words[k];
            if (!same(a,old)) w[k]=u>=m ? (a.a=='A'?2.8:1.) : a.kind==0?2.6:a.kind==1?1.6:.7;
        }
        t.put(s,t.words[rng.draw(w)]);
    }
    Seq seed_sequence(int mode) {
        Seq s(p.n,'A');
        normalize(s);
        for (int u : movable) {
            if (u>=m) {
                if (rng.uniform()>.48) draw(s,u);
            } else draw(s,u);
        }
        for (auto& stem : stems) {
            int orientation=rng.index(2);
            for (int k=0;k<int(stem.size());++k) {
                int a=mode%4==2 ? rng.index(6)%4 : orientation^(mode%4==1 && k%2);
                auto& t=units[stem[k]];
                Word w{"GCAU"[a],"CGUA"[a],a/2};
                if (allowed(t,w)) t.put(s,w);
            }
        }
        for (auto& l : loops) if (l.deps.size()==1 && l.units.size()>=4) {
            auto& t=units[l.deps[0]];
            if (!g.children[t.i+1].empty() || units[l.units.front()].i<t.i) continue;
            const char* motif=std::array<const char*,5>{"GAAA","GCAA","GUAA","UUCG","GUGA"}[rng.index(5)];
            for (int k=0;k<(l.units.size()==4?4:1);++k) {
                int i=units[l.units[k]].i;
                if (!p.locked[i]) s[i]=l.units.size()==4?motif[k]:'G';
            }
            Word cg{'C','G',0};
            if (l.units.size()==4 && allowed(t,cg)) t.put(s,cg);
        }
        return s;
    }

    static auto rank(double w) {
        return [w](const Parent& a,const Parent& b){return a->merit(w)<b->merit(w);};
    }
    void prune() {
        if (archive.size()<=280) return;
        Archive chosen;
        std::unordered_set<Seq> used, signatures;
        auto add=[&](const Parent& a){ if (used.insert(a->seq).second) chosen.push_back(a); };
        for (double w : weights) {
            std::partial_sort(archive.begin(),archive.begin()+23,archive.end(),rank(w));
            for (int i=0;i<23;++i) add(archive[i]);
        }
        std::sort(archive.begin(),archive.end(),rank(.2));
        for (auto& a : archive) {
            if (signatures.insert(a->pred).second || a->seq==out.seq) add(a);
            if (chosen.size()>=175) break;
        }
        shuffle(archive);
        int limit=chosen.size()+20;
        for (auto& a : archive) if (int(chosen.size())<limit || a->seq==out.seq) add(a);
        archive.swap(chosen);
    }
    Parent record(State a) {
        auto r=std::make_shared<Record>();
        static_cast<State&>(*r)=std::move(a);
        r->bad.resize(units.size());
        r->gc=counts(r->seq)[0];
        auto pred=pair_table(r->pred);
        for (int i : r->defects) {
            if (g.pt0[i]>i) r->missing.push_back(at[i]);
            int count=(g.pt0[i]>=0)+(pred[i]>=0);
            for (int k=std::max(0,i-1);k<=std::min(p.n-1,i+1);++k)
                r->bad[at[k]]+=count*(k==i?3.:.55);
        }
        auto core=r->bad;
        for (auto& l : loops) {
            auto hot=[&](int u){return core[u]>0 && units[u].size>1;};
            if (std::any_of(l.units.begin(),l.units.end(),hot) ||
                std::any_of(l.deps.begin(),l.deps.end(),hot)) {
                for (int u : l.units) r->bad[u]+=.3;
                for (int u : l.deps) r->bad[u]+=.3;
            }
        }
        for (int u : movable) if (r->bad[u]>0) r->hot.push_back(u);
        if (r->hot.empty()) r->hot=movable;
        archive.push_back(r);
        prune();
        return r;
    }

    // Single-link clustering of normalized mutual information between
    // lock-filtered alleles. Short structural groups contribute a prior.
    void learn() {
        Archive sample;
        std::unordered_set<Seq> unique;
        auto add=[&](Parent a){ if (unique.insert(a->seq).second) sample.push_back(a); };
        for (auto& walker : pop) add(walker.current);
        for (double w : weights) {
            auto end=archive.begin()+std::min<size_t>(12,archive.size());
            std::partial_sort(archive.begin(),end,archive.end(),rank(w));
            for (auto it=archive.begin();it!=end;++it) add(*it);
        }
        if (sample.size()<8) return;
        Ids active=movable;
        if (active.size()>320) {
            Weights priority(units.size());
            for (int u : active) for (auto& a : sample) priority[u]+=a->bad[u];
            std::partial_sort(active.begin(),active.begin()+240,active.end(),
                              [&](int i,int j){return priority[i]>priority[j];});
            std::shuffle(active.begin()+240,active.end(),rng.gen);
            active.resize(320);
        }
        int n=active.size(), count=sample.size();
        std::vector<Ids> alleles(n), clusters(n);
        Weights entropy(n), prior(n*n);
        Ids index(units.size(),-1), root(n);
        for (int i=0;i<n;++i) {
            int u=active[i];
            index[u]=i;
            clusters[i]={u};
            root[i]=i;
            auto& t=units[u];
            int freq[6]={};
            for (auto& r : sample) {
                Word w=t.read(r->seq);
                int a=0;
                while (a<t.size && !same(t.words[a],w)) ++a;
                if (a==t.size) return;
                ++freq[a];
                alleles[i].push_back(a);
            }
            for (double f : freq) if (f) entropy[i]-=f/count*std::log(f/count);
        }
        family.resize(fixed);
        for (auto& v : memberships) while (!v.empty() && size_t(v.back())>=fixed) v.pop_back();
        for (auto& group : family) if (group.size()<=14)
            for (int u : group) for (int v : group) if (index[u]>=0 && index[v]>=0)
                prior[index[u]*n+index[v]]+=.13/std::sqrt(group.size()-1.);
        std::vector<std::tuple<double,int,int>> edges;
        for (int i=0;i<n && !done();++i) for (int j=0;j<i;++j) {
            int freq[36]={};
            for (int k=0;k<count;++k) ++freq[6*alleles[i][k]+alleles[j][k]];
            double mi=entropy[i]+entropy[j];
            for (double f : freq) if (f) mi+=f/count*std::log(f/count);
            edges.emplace_back(-prior[i*n+j]-mi/std::sqrt((entropy[i]+.12)*(entropy[j]+.12)),i,j);
        }
        std::sort(edges.begin(),edges.end());
        auto find=[&](int i){while (i!=root[i]) i=root[i]; return i;};
        for (auto [score,i,j] : edges) {
            int a=find(i),b=find(j);
            if (a==b) continue;
            if (clusters[a].size()<clusters[b].size()) std::swap(a,b);
            root[b]=a;
            clusters[a].insert(clusters[a].end(),clusters[b].begin(),clusters[b].end());
            if (clusters[a].size()<=56) add_group(clusters[a],false);
        }
    }

    int pivot(const Walker& w) {
        auto& ids=w.anchor?w.area:w.current->hot;
        Weights scores;
        for (int u : ids) scores.push_back(.3+w.current->bad[u]+(w.anchor?.35*w.anchor->bad[u]:0));
        return ids[rng.draw(scores)];
    }
    Ids block(const Walker& w) {
        int u=pivot(w);
        if (family.empty()) return {u};
        auto& list=memberships[u];
        if (list.empty() || rng.uniform()>.83) return rng.pick(family);
        Ids candidates;
        Weights scores;
        for (int k=0;k<7;++k) {
            int j=rng.pick(list);
            double score=.2;
            for (int v : family[j]) score+=w.current->bad[v];
            candidates.push_back(j);
            scores.push_back(score/std::pow(family[j].size(),.75));
        }
        return family[candidates[rng.draw(scores)]];
    }
    Parent mix(Seq& s, Ids& group, const Walker& w) {
        Parent best;
        if (!inherited.empty() && rng.uniform()<.15) {
            auto& saved=inherited[rng.index(inherited.size())];
            group=saved.first;
            best=saved.second;
        } else {
            double low=1e30, scale=std::pow(group.size(),.7);
            bool random=rng.uniform()<.22;
            for (int k=0;k<12;++k) {
                Parent a=rng.uniform()<.62?rng.pick(archive):rng.pick(pop).current;
                int edits=0;
                double errors=0;
                for (int u : group) {
                    auto& t=units[u];
                    edits+=!same(t.read(s),t.read(a->seq));
                    errors+=a->bad[u]-w.current->bad[u];
                }
                if (!edits) continue;
                double score=errors/scale+.035*a->merit(w.weight)-.025*edits+rng.uniform()*.65;
                if (score<low) { best=a; low=score; }
                if (random) break;
            }
        }
        if (best) copy(s,best->seq,group);
        return best;
    }
    void mutate(Seq& s, Ids& group, bool broad) {
        if (group.size()>7) { shuffle(group); group.resize(2+rng.index(6)); }
        if (broad && group.size()<3) for (int k=0;k<3;++k) group.push_back(rng.pick(movable));
        bool flip=rng.uniform()<.25;
        for (int u : group) if (flip || group.size()==1 || rng.uniform()<.85)
            draw(s,u,rng.uniform()<.48,flip);
    }
    bool single(Walker& w, Seq& s, Ids& changed) {
        if (w.queue.empty()) {
            Ids list=w.anchor?w.area:w.current->hot;
            if (!w.anchor) {
                shuffle(list);
                std::stable_sort(list.begin(),list.end(),[&](int a,int b){
                    return w.current->bad[a]>w.current->bad[b];
                });
                if (list.size()>52) list.resize(52);
                Mask selected=mask(list);
                Ids other=movable;
                shuffle(other);
                int extra=0;
                for (int u : other) if (!selected[u]) {
                    list.push_back(u);
                    if (++extra==14) break;
                }
            }
            for (int u : list) {
                auto& t=units[u];
                double priority=w.current->bad[u]+(w.anchor?.45*w.anchor->bad[u]:0);
                for (int k=0;k<t.size;++k) if (!same(t.read(s),t.words[k])) {
                    double score=w.anchor?priority/(.7+rng.uniform())-1.5*rng.uniform()
                                         :priority/(1+.7*rng.uniform())-2*rng.uniform();
                    w.queue.emplace_back(score,u,k);
                }
            }
            std::sort(w.queue.begin(),w.queue.end());
        }
        if (w.queue.empty()) return false;
        auto [score,u,k]=w.queue.back();
        w.queue.pop_back();
        changed={u};
        units[u].put(s,units[u].words[k]);
        return true;
    }
    bool exchange(Seq& s, int u, Walker& w, Ids& changed) {
        if (u>=m) {
            Ids choices;
            for (int v : w.area) if (v<m) choices.push_back(v);
            if (choices.empty()) return false;
            u=rng.pick(choices);
        }
        auto& t=units[u];
        int kind=t.read(s).kind;
        Ids candidates;
        Weights scores;
        auto local=mask(w.area);
        bool near=rng.uniform()<.35;
        for (int v=0;v<m;++v) {
            auto& d=units[v];
            int other=d.read(s).kind;
            if (other==kind || d.size<2) continue;
            auto has=[](const auto& unit,int q) {
                for (int k=0;k<unit.size;++k) if (unit.words[k].kind==q) return true;
                return false;
            };
            if (!has(t,other) || !has(d,kind)) continue;
            candidates.push_back(v);
            scores.push_back((.5+std::sqrt(stems[owner[v]].size()))/(.6+w.current->bad[v])
                             *(near && local[v]?10.:1.));
        }
        if (candidates.empty()) return false;
        int v=candidates[rng.draw(scores)];
        auto put=[&](int index,int q) {
            auto& d=units[index];
            Ids choices;
            for (int k=0;k<d.size;++k) if (d.words[k].kind==q) choices.push_back(k);
            d.put(s,d.words[rng.pick(choices)]);
        };
        put(u,units[v].read(s).kind);
        put(v,kind);
        changed={u,v};
        return true;
    }

    // Retain the path to the root and nearby failing motifs. Only cut a
    // correctly folded branch, keeping its outer pair as a real interface.
    bool reduce(const Record& a, int u, int mode, Patch& result) {
        const int ascent=std::array<int,6>{2,4,6,3,5,7}[mode%6];
        const int radius=std::array<int,6>{3,4,4,5,3,5}[mode%6];
        int root=u;
        for (int k=0;k<ascent && parent[root]>=0;++k) root=parent[root];
        int first=units[root].i, last=units[root].j;
        Mask keep(m);
        for (int v=u;v>=root;v=parent[v]) keep[v]=1;
        for (int v=root;v<m && units[v].i<=last;++v) {
            if (site[v]) return false;
            int x=u,y=v,dist=0;
            while (x!=y && dist<=radius) {
                if (x>y) x=parent[x]; else y=parent[y];
                ++dist;
            }
            if (dist<=radius) keep[v]=1;
        }
        Ids errors(p.n+1);
        for (int i : a.defects) ++errors[i+1];
        std::partial_sum(errors.begin(),errors.end(),errors.begin());
        Patch patch;
        Mask real(units.size());
        for (int i=first;i<=last && patch.mapping.size()<=65;++i) {
            int v=at[i], j=g.pt0[i];
            if (site[v]) return false;
            patch.mapping.push_back(i);
            real[v]=1;
            patch.target.push_back(p.states[0].target[i]);
            if (j>i && !keep[v] && !g.children[i+1].empty() && errors[j+1]==errors[i]) {
                patch.target+="(((....)))";
                patch.mapping.insert(patch.mapping.end(),10,-1);
                i=j-1;
            }
        }
        if (patch.mapping.size()>65) return false;
        for (int i : p.states[0].site_raw) if (i>=first && i<=last) return false;
        Seq key=std::to_string(mode%6);
        for (int v : movable) if (real[v]) patch.real.push_back(v);
        if (patch.real.empty()) return false;
        for (int i : patch.mapping) {
            key+="/"+std::to_string(i);
            if (i>=0) key+=a.seq[i];
        }
        if (!patches.insert(key).second) return false;
        Seq s=a.seq;
        if (mode%3) for (int v : area({u},3,36)) {
            if (real[v] && rng.uniform()<(mode%3==2?.7:.45)) draw(s,v,mode%3==1);
        }
        auto broad=mask(area({u},5,70));
        int cap=0;
        for (int i : patch.mapping) {
            if (i<0) {
                patch.start+="GUCGAAAGAC"[cap++%10];
            } else {
                bool locked=p.locked[i] || (!(mode%2) && !broad[at[i]]);
                patch.start+=locked?s[i]:char(std::tolower(s[i]));
            }
        }
        result=std::move(patch);
        return true;
    }

    bool can_inverse() const {
        return !ef && (p.folder=="Vienna" ? hub.v1.has_inverse() : hub.v2.has_inverse());
    }
    void transplants() {
        if (!can_inverse()) return;
        Archive ranked;
        for (auto& a : archive) if (!a->missing.empty() && a->bp<=28 && a->gap<=25) ranked.push_back(a);
        if (ranked.empty()) return;
        std::sort(ranked.begin(),ranked.end(),rank(.3));
        auto closest=*std::min_element(ranked.begin(),ranked.end(),[](auto& a,auto& b){
            return std::tie(a->bp,a->gap)<std::tie(b->bp,b->gap);
        });
        Archive parents={ranked[0],closest,ranked[rng.index(std::min<int>(8,ranked.size()))]};
        int jobs=closest->bp<=5?5:closest->bp==6?3:2;
        for (int job=0;job<jobs && !done();++job,++serial) {
            Parent a=parents[serial%parents.size()];
            Ids missing=a->missing;
            shuffle(missing);
            std::stable_sort(missing.begin(),missing.end(),[&](int i,int j){
                return std::make_pair(attempts[i],stems[owner[i]].size()) <
                       std::make_pair(attempts[j],stems[owner[j]].size());
            });
            Patch patch;
            for (int k=0;k<std::min(18,std::max(4,int(missing.size())*3));++k) {
                int u=missing[k%missing.size()];
                if (reduce(*a,u,serial+k,patch)) { ++attempts[u]; break; }
            }
            if (patch.mapping.empty() || done()) continue;
            progress("invc_rinv");
            Seq answer;
            double distance;
            bool ok=p.folder=="Vienna" ? hub.v1.inverse_fold(patch.start,patch.target,answer,distance)
                                        : hub.v2.inverse_fold(patch.start,patch.target,answer,distance);
            if (!ok || answer.size()!=patch.mapping.size()) continue;
            Seq raw=a->seq;
            for (size_t k=0;k<answer.size();++k)
                if (patch.mapping[k]>=0) raw[patch.mapping[k]]=answer[k];
            if (raw==a->seq) continue;
            // Reject any incompatible pair instead of normalizing inside a graft.
            for (int u : patch.real) if (!allowed(units[u],units[u].read(raw))) ok=false;
            if (!ok) continue;
            prepare(*a);
            Batch proposals;
            Ids frozen=patch.real;
            for (int i : p.states[0].site_raw) if (i>=0 && i<p.n) frozen.push_back(at[i]);
            for (int k=0;k<2;++k) {
                Seq s=raw;
                if (balance(s,frozen,&a->seq)) screen(proposals,s,k,*a);
            }
            for (auto& state : fold_batch(proposals,2,"invc_rinv")) {
                Parent child=record(std::move(state));
                double weight=weights[1+rng.index(4)];
                auto worst=std::max_element(pop.begin(),pop.end(),[&](auto& x,auto& y){
                    return x.current->merit(weight)<y.current->merit(weight);
                });
                if (child->merit(weight)<worst->current->merit(weight)) {
                    *worst=Walker{child,nullptr,weight};
                    inherited.emplace_back(patch.real,child);
                    if (inherited.size()>64) inherited.pop_front();
                }
            }
        }
    }

    bool proposal(Walker& w, Seq& s, bool birth) {
        Ids changed;
        Parent donor;
        double r=rng.uniform();
        s=w.current->seq;
        if (birth) {
            if (!polish && r<.12) return balance(s=seed_sequence(rng.index(4)),{},nullptr,true);
            int n=std::min<int>(24,archive.size());
            donor=archive[int(r*r*n)];
            s=donor->seq;
            int count=1+rng.index(3);
            for (int k=0;k<count;++k) {
                Ids group=block(w);
                if (mix(s,group,w)) changed.insert(changed.end(),group.begin(),group.end());
            }
            Ids group=block(w);
            mutate(s,group,true);
            changed.insert(changed.end(),group.begin(),group.end());
        } else if (r<(w.anchor?.39:.47)) {
            if (!single(w,s,changed)) return false;
        } else if (!w.anchor) {
            changed=block(w);
            if (r<.88) donor=mix(s,changed,w);
            if (!donor) mutate(s,changed,w.stale>100);
        } else {
            int u=pivot(w);
            if (r<.61) {
                if (!exchange(s,u,w,changed)) return false;
            } else {
                Mask avail=mask(w.area);
                if (r<.75) {
                    for (int v : area({u},2+rng.index(4),40)) if (avail[v]) {
                        if (v>=m && rng.uniform()>.18) continue;
                        draw(s,v,true);
                        changed.push_back(v);
                    }
                } else {
                    int count=std::array<int,8>{2,2,2,3,3,4,5,7}[rng.index(8)];
                    changed={u};
                    avail[u]=0;
                    while (int(changed.size())<count) {
                        Ids next;
                        for (int a : changed) for (int b : adjacent[a]) if (avail[b]) next.push_back(b);
                        if (next.empty()) for (int v : w.area) if (avail[v]) next.push_back(v);
                        if (next.empty()) break;
                        int v=rng.pick(next);
                        changed.push_back(v);
                        avail[v]=0;
                    }
                    bool preserve=rng.uniform()<.55;
                    for (int v : changed) draw(s,v,preserve);
                }
            }
        }
        return s!=w.current->seq && balance(s,changed,donor?&donor->seq:nullptr);
    }
    void reset(int i, bool enlarge=false) {
        auto& w=replicas[i];
        w=Walker{anchor,anchor,repair_weights[i],temperatures[i]};
        w.best=anchor->merit(w.weight)+.002*anchor->gc;
        Ids centers;
        for (int pos : anchor->defects) centers.push_back(at[pos]);
        std::sort(centers.begin(),centers.end());
        centers.erase(std::unique(centers.begin(),centers.end()),centers.end());
        w.area=area(centers,radii[i]+enlarge);
        if (w.area.empty()) w.area=movable;
    }
    void sync() {
        Parent best=anchor;
        for (auto& a : archive) if (a->bp<=12 && a->gap<=4 && (!best || rank(.15)(a,best))) best=a;
        // Engines without RNAinverse also get a confined walk before
        // reaching the usual close-to-solution threshold.
        if (!best && !can_inverse()) best=*std::min_element(archive.begin(),archive.end(),rank(.15));
        if (best==anchor) return;
        anchor=best;
        for (int i=0;i<6;++i) {
            auto old=replicas[i];
            reset(i);
            if (i>=2 && old.current && old.current->merit(old.weight)<=anchor->merit(old.weight)+.5+2*old.temperature) {
                replicas[i].current=old.current;
                for (int pos : old.current->defects) replicas[i].area.push_back(at[pos]);
                auto& ids=replicas[i].area;
                std::sort(ids.begin(),ids.end());
                ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
                ids=area(ids,0);
            }
        }
    }
    void step(Walker& w) {
        const bool birth=!w.anchor && w.stale>=(p.n<120?170:300);
        if (birth) std::sort(archive.begin(),archive.end(),rank(w.weight));
        prepare(*w.current);
        Batch batch;
        for (int k=0;k<45 && batch.size()<10 && !done();++k) {
            Seq s;
            if (proposal(w,s,birth)) screen(batch,s,k,*w.current);
        }
        Parent winner;
        auto score=[&](Parent a){return a->merit(w.weight)+(w.anchor?.002*a->gc:0);};
        for (auto& state : fold_batch(batch,4,w.anchor?"invc_repair":"invc_xover")) {
            auto child=record(std::move(state));
            if (!winner || score(child)<score(winner) ||
                (score(child)==score(winner) && rng.uniform()<.5)) winner=child;
            ++w.age;
            ++w.stale;
        }
        if (!winner) { ++w.failed; return; }
        w.failed=0;
        if (birth) { w=Walker{winner,nullptr,w.weight}; return; }
        double delta=score(winner)-score(w.current);
        bool accept=delta < -1e-7;
        if (w.anchor) {
            accept=delta<=1e-7 || (w.temperature>0 && rng.uniform()<std::exp(-delta/w.temperature));
        } else if (std::abs(delta)<1e-7) {
            int rarity=0;
            for (int u : movable) {
                auto& t=units[u];
                auto old=t.read(w.current->seq), next=t.read(winner->seq);
                if (same(old,next)) continue;
                for (auto& x : pop) {
                    Word allele=t.read(x.current->seq);
                    rarity+=same(old,allele)-same(next,allele);
                }
            }
            accept=rarity>0 || rng.uniform()<.32;
        }
        if (accept) {
            if (delta < -1e-7) w.queue.clear();
            if (score(winner)<w.best-1e-7) { w.stale=0; w.best=score(winner); }
            w.current=winner;
        }
    }

    void run(const std::vector<Seq>& seeds) {
        if (!valid || done()) return;
        build_groups();
        auto seed=[&](Seq s) {
            if (done() || int(s.size())!=p.n) return;
            normalize(s);
            if (!balance(s,{},nullptr,true)) return;
            State a;
            if (judge(s,"invc_pop",a)) record(std::move(a));
        };
        for (auto s : seeds) {
            if (done() || int(s.size())!=p.n) continue;
            normalize(s);
            // A near miss can fold exactly but still exceed a quota. Keep
            // its phenotype as a rival and try several legal restitutions.
            if (debt(counts(s)) && !runs(s)) {
                State raw;
                judge(s,"invc_pop",raw);
                for (int k=0;k<4 && !done();++k) {
                    Seq alt=s;
                    if (repair(alt)) seed(alt);
                }
            }
            seed(s);
        }
        if (polish && archive.empty()) return;
        int size=p.n<90?12:p.n<200?18:30;
        if (!polish && !done()) {
            seed(seed_sequence(0));
            // Approximate the three optimized starts with target energy
            // coordinate sweeps from independent quota-aware openings.
            Archive optimized;
            for (int k=0;k<3 && !done();++k) {
                Seq s=opening(k);
                complete(s,movable);
                size_t n=archive.size();
                seed(s);
                if (archive.size()>n) optimized.push_back(archive.back());
            }
            for (int k=0;k<size && int(archive.size())<size && !done() && !movable.empty();++k) {
                if (optimized.empty() || k%3==2) seed(seed_sequence(k+1));
                else {
                    Seq s=rng.pick(optimized)->seq;
                    Ids list=movable;
                    shuffle(list);
                    int count=2+rng.index(std::min<int>(13,movable.size()/7+2));
                    for (int j=0;j<std::min<int>(count,list.size());++j) draw(s,list[j],k%3==0);
                    seed(s);
                }
            }
        }
        if (archive.empty() || movable.empty() || done()) return;
        std::sort(archive.begin(),archive.end(),rank(.2));
        for (int k=0;k<size;++k) pop.push_back(Walker{archive[k%archive.size()],nullptr,weights[k%6]});
        int learned=out.evals, patched=-10000, cursor=0, turn=0, idle=0;
        for (int round=1;!done() && idle<40;++round) {
            int before=out.evals;
            if (before-learned>=std::max(1000,40*size)) { learn(); learned=before; }
            if (before-patched>=(out.bp<=6?256:640)) {
                transplants();
                patched=before;
            }
            if (done()) break;
            sync();
            if (anchor && round%2==0) {
                int i=cursor++%6;
                auto& w=replicas[i];
                if (w.failed>=4 || w.age>=2400+200*radii[i] || w.stale>=1600+200*radii[i]) reset(i,true);
                step(w);
            } else {
                int k=(turn-turn/4)%size;
                ++turn;
                if (turn%4==0) {
                    auto better=rank(weights[turn/4%6]);
                    for (int i=0;i<size;++i) if (better(pop[i].current,pop[k].current)) k=i;
                }
                step(pop[k]);
            }
            if (round%80==0 || idle>6) {
                auto stale=std::max_element(pop.begin(),pop.end(),[](auto& a,auto& b){return a.stale<b.stale;});
                if (idle>6 && !polish) seed(seed_sequence(round));
                auto better=rank(weights[round/80%6]);
                Parent elite=*std::min_element(archive.begin(),archive.end(),better);
                if (idle>6) elite=archive.back();
                if (idle>6 || std::all_of(pop.begin(),pop.end(),[&](auto& a){return better(elite,a.current);}))
                    *stale=Walker{elite,nullptr,stale->weight};
            }
            idle=before==out.evals?idle+1:0;
        }
    }
};
} // namespace detail

inline void solve_solver_c_full(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                                double deadline, std::atomic<bool>& stop_flag,
                                int worker_id, int seed, SolveOutcome& out,
                                const std::vector<std::string>& init_seqs = {},
                                bool polish_only = false) {
    inv_de::detail::solve<detail::Solver>(pz,g,hub,deadline,stop_flag,worker_id,seed,out,init_seqs,polish_only);
}
} // namespace rnanvil::inv_c
