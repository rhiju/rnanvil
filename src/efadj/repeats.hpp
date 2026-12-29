#pragma once
#include "design.hpp"

namespace efadj {
// Optional sequence priors inferred from repeated pairing patterns.
// Score each possible tiling by the compression of the target pair list
// subject to the rule that a column should have a consistent partner.
// No information about the puzzle name, tier or generation method is used.
struct Repeats {
    struct Group {
        int l,r;
        vector<int> sites;
        vector<int> allowed;
    };
    const Problem& a;
    int period=0;
    vector<Group> groups;
    vector<array<int,4>> seen;
    vector<int> group;
    explicit Repeats(const Problem& a):a(a),group(a.n,-1){
        if(a.pairs.size()<4)return;
        double best=.30*a.pairs.size();
        for(int d=2;2*d<=a.n;++d)if(a.n%d==0){
            std::map<std::pair<int,int>,int> counts;
            vector<int> freq(d);
            for(int i:a.pairs){
                int l=i%d,r=a.pt[i]%d;
                ++counts[{min(l,r),max(l,r)}];++freq[l];++freq[r];
            }
            double score=0;
            for(auto [lr,c]:counts)if(c>1&&lr.first!=lr.second)
                score+=(c-1.)*c/max(freq[lr.first],freq[lr.second]);
            if(score>best){best=score;period=d;}
        }
        if(!period)return;
        seen.resize(period);
        for(int i=0;i<a.n;++i)if(a.p.locked[i])++seen[i%period][base_code(a.fixed[i])];
        for(int i:a.pairs) {
            int u=i%period,v=a.pt[i]%period,l=min(u,v),r=max(u,v);
            int k=0;
            for(;k<int(groups.size());++k)if(groups[k].l==l&&groups[k].r==r)break;
            if(k==int(groups.size()))groups.push_back({l,r,{},{}});
            groups[k].sites.push_back(i);group[i]=k;
        }
        for(auto& g:groups)for(int t=0;t<6;++t){
            bool ok=true;
            for(int i:g.sites){
                int b=orient(i,t);
                ok&=a.allowed(i,bases[b][0])&&a.allowed(a.pt[i],bases[b][1]);
            }
            if(ok)g.allowed.push_back(t);
        }
    }
    int orient(int i,int t)const{return t^(i%period>a.pt[i]%period);}
    void assign(string& s,const Group& g,int t)const {
        for(int i:g.sites)a.put(s,i,orient(i,t));
    }
    // Orient pairs using the observed locked copies. Match counts in
    // expectation, then restore the exact bounds after projection.
    string seed(RNG& rng,int variant)const {
        if(!period)return {};
        string s=a.p.begin_seq;
        auto prior=[&](int h,int b){
            double v=seen[h][b];
            if(variant%3==0&&v>0)v+=2;
            return v;
        };
        for(int i:a.free){
            double best=-1;
            for(int b=0;b<4;++b){
                double v=prior(i%period,b)+uniform(rng)+
                         (b==0?(variant%4==0?100:variant%4==1?.85:.3):0);
                if(v>best){best=v;s[i]=code_base(b);}
            }
        }
        vector<int> order(groups.size());
        std::iota(order.begin(),order.end(),0);
        std::shuffle(order.begin(),order.end(),rng);
        vector<array<double,6>> w(groups.size());
        for(int k:order) {
            const auto& g=groups[k];
            for(int t:g.allowed){
                int b=base_code(bases[t][0]),c=base_code(bases[t][1]);
                double support=prior(g.l,b)+prior(g.r,c);
                w[k][t]=support*(variant%5==0?.45:3)+uniform(rng);
            }
        }
        std::stable_sort(order.begin(),order.end(),[&](int i,int j){
            return *std::max_element(w[i].begin(),w[i].end())>*std::max_element(w[j].begin(),w[j].end());
        });
        Counts k{};
        int left=a.pairs.size();
        for(int h:order){
            const auto& g=groups[h];
            int cnt=g.sites.size();
            left-=cnt;
            double top=-1e30;
            int b=-1;
            for(int t:g.allowed) {
                int need=0,extra=0;
                for(int j=0;j<3;++j){
                    int p=k[j]+(t/2==j?cnt:0);
                    need+=max(0,a.lo[j]-p);
                    extra+=max(0,p-a.hi[j]);
                }
                double sc=w[h][t]-100*(extra+max(0,need-left));
                if(sc>top){b=t;top=sc;}
            }
            if(b>=0){assign(s,g,b);k[b/2]+=cnt;}
            else for(int i:g.sites){
                int t=pick(rng,a.opts[i]);
                a.put(s,i,t);++k[t/2];
            }
        }
        if(variant%2)for(auto& g:groups) {
            int u=g.sites[0],b=orient(u,a.id(s,u));
            for(int i:a.free){
                if(i%period==g.l)s[i]=bases[b][0];
                if(i%period==g.r)s[i]=bases[b][1];
            }
        }
        if(!a.repair(s,rng))return {};
        return s;
    }
    void vary(RNG& rng,string& s)const {
        const auto& g=pick(rng,groups);
        if(g.allowed.empty())return;
        int t=pick(rng,g.allowed),old=orient(g.sites[0],a.id(s,g.sites[0]));
        if(t/2!=old/2) {
            vector<std::pair<int,int>> donors;
            for(int j=0;j<int(groups.size());++j){
                const auto& h=groups[j];
                if(h.sites.size()!=g.sites.size()||a.id(s,h.sites[0])/2!=t/2)continue;
                for(int b:h.allowed)if(b/2==old/2)donors.emplace_back(j,b);
            }
            if(!donors.empty()){
                auto [j,b]=pick(rng,donors);
                assign(s,groups[j],b);
            }
        }
        assign(s,g,t);
    }
};
}
