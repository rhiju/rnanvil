#pragma once
#include "design.hpp"
#ifdef _OPENMP
#include <omp.h>
#else
#include <chrono>
inline int omp_get_thread_num() { return 0; }
inline double omp_get_wtime() {
    static const auto t0 = std::chrono::steady_clock::now();
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}
#endif
namespace efadj {
struct Move {
    double delta;
    int i,t,j=-1,u=-1;
    bool operator<(const Move& b) const{return delta<b.delta;}
    void apply(const Problem& a,string& s) const {
        a.put(s,i,t);
        if(j>=0)a.put(s,j,u);
    }
};

// singles always refer to nucleotide indices and codes, flips and swaps
// to the 5' endpoint and pair option. Include even locked moves here so
// callers can inspect all 3*n and 6*P Taylor estimates before filtering.
// Correct the nucleotide Taylor scores of simultaneous pair substitutions
// in factor space. Only motifs containing both endpoints need a correction.
// This remains a first-order estimate in the factors, not a predicted fold.
inline double joint_correction(const Problem& a,const Params::PFScaleTables<double>& tb,
              const vector<Local>& local,const string& s,int i,int t) {
    int j=a.pt[i];
    if(s[i]==bases[t][0]||s[j]==bases[t][1])return 0;
    double score=0;
    for(int k=max(0,i-1);k<=i+1;++k)for(int h=j-1;h<=min(a.n-1,j+1);++h){
        if(h-k<4)continue;
        auto& d=local[k*a.n+h];
        auto value=[&](char l,char r) {
            auto x=[&](int z){return z<0||z==a.n?4:base_code(z==i?l:z==j?r:s[z]);};
            auto q=lookup(tb,x(k),x(h),x(k+1),x(h-1),x(k-1),x(h+1));
            return d.bp*q.bp+d.ai*q.ai+d.bi*q.bi+d.st*q.st+d.ao*q.ao+d.bo*q.bo+
                   d.bl*q.bl+d.br*q.br+d.ii*q.ii;
        };
        char l=bases[t][0],r=bases[t][1];
        score+=(value(l,r)-value(s[i],r))-(value(l,s[j])-value(s[i],s[j]));
    }
    return score;
}
struct Ranking {
    vector<Move> singles,flips,swaps;
    Ranking(const Problem& a,const string& s,const Soft& dx,
            const Params* p=nullptr,const Result* r=nullptr){
        Params::PFScaleTables<double> tb;
        if(r)tb.build(*p,r->sc,a.n);
        auto d=[&](int i,int b){return dx[i][b]-dx[i][base_code(s[i])];};
        for(int i=0;i<a.n;++i)for(int b=0;b<4;++b)if(b!=base_code(s[i]))
            singles.push_back({d(i,b),i,b});
        vector<array<double,6>> costs(a.n);
        for(int i:a.pairs)for(int t=0;t<6;++t) {
            double e=d(i,base_code(bases[t][0]))+d(a.pt[i],base_code(bases[t][1]));
            if(r)e+=joint_correction(a,tb,r->local,s,i,t);
            costs[i][t]=e;flips.push_back({e,i,t});
        }
        for(int i:a.pairs)for(int j:a.pairs)if(j>i){
            int h=a.id(s,i)/2,k=a.id(s,j)/2;
            if(h==k)continue;
            for(int t:a.opts[i])if(t/2==k)
                for(int b:a.opts[j])if(b/2==h)
                    swaps.push_back({costs[i][t]+costs[j][b],i,t,j,b});
        }
        for(auto* v:{&singles,&flips,&swaps})std::sort(v->begin(),v->end());
    }
    vector<Move> candidates(const Problem& a,const string& s,int cap) const {
        Counts k=a.counts(s);
        vector<Move> out;
        for(auto m:singles)if(a.pt[m.i]<0&&!a.p.locked[m.i])out.push_back(m);
        for(auto m:flips) {
            int c=a.id(s,m.i);
            if(c==m.t||!a.allowed(m.i,bases[m.t][0])||!a.allowed(a.pt[m.i],bases[m.t][1]))continue;
            int x=c/2,y=m.t/2;
            if(x==y||(k[x]>a.lo[x]&&k[y]<a.hi[y]))out.push_back(m);
        }
        int lim=min(int(swaps.size()),cap);
        out.insert(out.end(),swaps.begin(),swaps.begin()+lim);
        std::sort(out.begin(),out.end());
        return out;
    }
};

struct Design : Score {
    string s,method;
};
struct Trial {
    string s,method;
    int chain;
    Score score;
};
struct Continuous {
    Soft z,m,v;
    RNG rng;
    int step=0;
    explicit Continuous(uint64_t seed):rng(seed){}
    void reset(const Problem& a,const string& s,double strength) {
        step=0; z.assign(a.n,{});m=v=z;
        for(int i=0;i<a.n;++i) {
            for(double& t:z[i])t=uniform(rng)*.9;
            z[i][base_code(s[i])]+=strength;
        }
    }
    string advance(const Problem& a,Engine& engine,int period,bool tight) {
        double tau=1.05-.55*step/period;
        Soft x=z;
        for(auto& r:x){
            double top=*std::max_element(r.begin(),r.end()),sum=0;
            for(double& c:r)sum+=(c=std::exp((c-top)/tau));
            for(double& c:r)c/=sum;
        }
        clamp(x,a.fixed);
        auto f=engine.relaxed(x);
        Matrix g;
        if(a.tk&&tight)boundary_loss(a,f.p,&g,.006);
        else objective(a,f.p,&g,a.tk?.205:.8);
        auto r=engine.relaxed(x,g,a.fixed);
        quota_loss(a,x,r.dx);
        ++step;
        for(int i=0;i<a.n;++i)if(!a.p.locked[i]){
            double avg=0;
            for(int b=0;b<4;++b)avg+=x[i][b]*r.dx[i][b];
            for(int b=0;b<4;++b){
                double d=x[i][b]*(r.dx[i][b]-avg)/tau;
                m[i][b]=.9*m[i][b]+.1*d;
                v[i][b]=.99*v[i][b]+.01*d*d;
                z[i][b]-=.21*m[i][b]/(std::sqrt(v[i][b])+1e-8);
            }
        }
        return a.project(z,rng);
    }
};

struct Chain {
    Design cur,elite;
    RNG rng;
    int stall=0;
    vector<int> focus;
    std::unordered_set<string> tabu;
    explicit Chain(uint64_t seed):rng(seed){}
    void reset(const Design& src){cur=elite=src;stall=0;tabu.clear();tabu.insert(src.s);}
    void mark(const Problem& a){
        focus.clear();
        for(int i=0;i<a.n;++i)if(a.pt[i]!=cur.pred[i]){
            for(int j=max(0,i-3);j<=min(a.n-1,i+3);++j) {
                int h=a.site(j);
                if(a.pt[h]<0?a.p.locked[h]:a.opts[h].size()<2)continue;
                focus.push_back(h);
                if(i==j)for(int q=0;q<5;++q)focus.push_back(h);
            }
        }
        if(focus.empty())focus=a.sites;
    }
    void change(const Problem& a,string& s,int i,int t){
        int old=a.id(s,i);
        if(old==t)return;
        if(a.pt[i]>=0&&old/2!=t/2){
            // Pair-class donor swap. Repair below also handles partially
            // locked donors and nonbinding class bounds.
            for(int k=0;k<16;++k){
                int j=pick(rng,a.pairs);
                if(a.id(s,j)/2!=t/2)continue;
                int b=2*(old/2)+(rng()%2);
                if(!a.allowed(j,bases[b][0])||!a.allowed(a.pt[j],bases[b][1]))continue;
                a.put(s,j,b);break;
            }
        }
        a.put(s,i,t);
    }
    void mutate(const Problem& a,string& s,int num,bool local) {
        if(a.sites.empty())return;
        for(int w=0;w<num;++w){
            int i=pick(rng,local&&!focus.empty()&&uniform(rng)<.80?focus:a.sites);
            int t;
            do {t=a.pt[i]<0?rng()%4:pick(rng,a.opts[i]);}while(t==a.id(s,i));
            change(a,s,i,t);
        }
    }
    void proposals(const Problem& a,vector<Trial>& out,int batch,int index,const Params& params,const Result* grad,
                   const Design& other) {
        mark(a);
        auto add=[&](string s,const char* method){
            if(s.empty()||tabu.count(s)||(!a.legal(s)&&!a.repair(s,rng)))return;
            if(tabu.insert(s).second)out.push_back({std::move(s),method,index,{}});
        };
        vector<Move> ranked;
        if(grad) {
            Ranking r(a,cur.s,grad->dx,&params,grad->local.empty()?nullptr:grad);
            ranked=r.candidates(a,cur.s,max(512,20*batch));
            int lim=batch/5;
            for(auto m:ranked){
                string s=cur.s;
                m.apply(a,s);
                add(std::move(s),"adjoint");
                if(int(out.size())>=lim)break;
            }
            // Include distinct one-site moves even if donors dominate the
            // leading ranks. Mix ranks at several depths to vary step size.
            int single=0;
            for(auto m:ranked)if(m.j<0&&single++<batch/8) {
                string s=cur.s;m.apply(a,s);add(std::move(s),"adjoint");
            }
            for(int k=0;k<batch&&!ranked.empty()&&int(out.size())<batch/2;++k) {
                string s=cur.s;
                int num=2+rng()%3;
                for(int j=0;j<num;++j){
                    int depth=min(int(ranked.size()),j==0?batch:batch*5);
                    const auto& m=ranked[int(depth*std::pow(uniform(rng),2.))%depth];
                    m.apply(a,s);
                }
                add(std::move(s),"adjoint-combo");
            }
        }
        for(int k=0;k<batch*6&&int(out.size())<batch;++k){
            string s=cur.s;
            const char* name="local";
            double u=uniform(rng);
            if(u<.09&&other.s!=s&&!other.s.empty()){
                name="recombine";
                int start=rng()%a.n,len=2+rng()%max(2,a.n/5);
                for(int i:a.sites)if((i-start+a.n)%a.n<len)a.put(s,i,a.id(other.s,i));
            } else if(u<.24&&!focus.empty()){
                int i=pick(rng,focus);
                if(a.stem[i]>=0){
                    name="helix";
                    for(int j:a.helices[a.stem[i]])
                        if(uniform(rng)<.7&&a.opts[j].size()>1)change(a,s,j,pick(rng,a.opts[j]));
                } else mutate(a,s,2,true);
            } else {
                int edits=uniform(rng)<.6?1:2+rng()%3;
                mutate(a,s,edits,true);
            }
            add(std::move(s),name);
        }
    }
};

struct Config {
    double seconds=60;
    int threads=16;
    uint64_t seed=1;
    bool cont=true,rank=true,verbose=false;
    vector<string> init;
};
} // namespace efadj
