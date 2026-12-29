#pragma once
#include "efold_adjoint.hpp"
#include <random>
#include <unordered_set>
namespace efadj {
using std::string;
using std::vector;
using std::array;
using std::min;
using std::max;
using rnanvil::base_code;
using rnanvil::code_base;
using rnanvil::pair_kind;
using rnanvil::Puzzle;
using RNG=std::mt19937_64;
inline constexpr const char* bases[]={"GC","CG","AU","UA","GU","UG"};
inline double uniform(RNG& r){return std::generate_canonical<double,53>(r);}
template<typename T> const T& pick(RNG& r,const vector<T>& a){return a[r()%a.size()];}
inline int pair_id(char a,char b){
    for(int t=0;t<6;++t) if(a==bases[t][0]&&b==bases[t][1])return t;
    return -1;
}
using Counts=array<int,3>;
struct Problem {
    const Puzzle& p;
    const int n;
    bool tk,runs=false;
    const vector<int>& pt;
    string fixed;
    Counts lo,hi;
    vector<int> pairs,free,sites,stem;
    vector<vector<int>> opts,helices;
    vector<double> difficulty;
    explicit Problem(const Puzzle& p):p(p),n(p.n),tk(p.folder=="EternaFoldThreshknot"),
        pt(p.states.at(0).target_pt),fixed(n,'.'),stem(n,-1),opts(n),difficulty(n) {
        if(!tk&&p.folder!="EternaFold") throw std::invalid_argument("unsupported folder");
        if(!p.valid||p.states.size()!=1) throw std::invalid_argument("expected one valid target");
        if(!tk&&rnanvil::has_crossing(pt))throw std::invalid_argument("crossing Viterbi target");
        if(!tk) for(int i=0;i<n;++i)if(pt[i]>i) {
            int branches=0,unpaired=0;
            for(int j=i+1;j<pt[i];++j) {
                if(pt[j]<0)++unpaired;
                else {++branches;j=pt[j];}
            }
            if(branches==1&&unpaired>30)throw std::invalid_argument("single loop exceeds model limit");
        }
        auto c=p.con;
        lo={c.min_gc,c.min_au,c.min_gu};
        hi={c.max_gc,c.max_au,c.max_gu};
        for(int& k:hi)if(k<0)k=n;
        for(int b=0;b<3;++b)if(lo[b]>hi[b])throw std::invalid_argument("inconsistent quotas");
        for(int k:c.max_consec)runs|=k>0;
        for(int i=0;i<n;++i) if(p.locked[i])fixed[i]=p.begin_seq[i];
        for(int i=0;i<n;++i){
            int j=pt[i];
            if(j<0&&!p.locked[i]) {free.push_back(i);sites.push_back(i);}
            if(j<=i)continue;
            if(j-i<4)throw std::invalid_argument("target span too small");
            pairs.push_back(i);
            for(int t=0;t<6;++t)
                if(allowed(i,bases[t][0])&&allowed(j,bases[t][1]))opts[i].push_back(t);
            if(opts[i].empty())throw std::invalid_argument("incompatible locked pair");
            if(opts[i].size()>1)sites.push_back(i);
            if(!i||pt[i-1]!=j+1)helices.emplace_back();
            stem[i]=stem[j]=int(helices.size())-1;
            helices.back().push_back(i);
        }
        for(int i:pairs) {
            int j=pt[i],len=helices[stem[i]].size();
            int cross=0;
            for(int a:pairs)cross+=((i<a&&a<j)!=(i<pt[a]&&pt[a]<j));
            // Short stems and stems with many mutually exclusive alternatives
            // get a larger share of stabilizing pairs in the initial ensemble.
            difficulty[i]=2.7/std::sqrt(len)+0.13*std::log(j-i)+0.07*std::log1p(cross);
        }
    }
    bool allowed(int i,char c)const{return fixed[i]=='.'||fixed[i]==c;}
    int site(int i)const{return pt[i]<0?i:min(i,pt[i]);}
    int id(const string& s,int i)const{return pt[i]<0?base_code(s[i]):pair_id(s[i],s[pt[i]]);}
    void put(string& s,int i,int t) const {
        if(pt[i]<0) s[i]=code_base(t);
        else {s[i]=bases[t][0];s[pt[i]]=bases[t][1];}
    }
    bool legal(const string& s) const {
        if(int(s.size())!=n||s.find_first_not_of("ACGU")!=string::npos)return false;
        for(int i=0;i<n;++i)if(!allowed(i,s[i]))return false;
        for(int i:pairs)if(id(s,i)<0)return false;
        return rnanvil::constraint_violation_count(p,s,pt)==0;
    }
    Counts counts(const string& s) const {
        Counts count{};
        for(int i:pairs)++count[id(s,i)/2];
        return count;
    }
    // Capacity repair in the three pair classes. An augmenting path can
    // always be chosen simple, hence at most two relabelings suffice per unit.
    bool repair(string& s,RNG& rng,const Soft* logits=nullptr) const {
        for(int i=0;i<n;++i)if(p.locked[i])s[i]=fixed[i];
        auto cost=[&](int i,int t) {
            if(!logits)return uniform(rng);
            return -(*logits)[i][base_code(bases[t][0])]-(*logits)[pt[i]][base_code(bases[t][1])];
        };
        for(int i:pairs) if(id(s,i)<0) put(s,i,pick(rng,opts[i]));
        Counts k=counts(s);
        for(int it=0;it<=int(pairs.size())*2;++it){
            bool high=false,low=false;
            for(int a=0;a<3;++a){high|=k[a]>hi[a];low|=k[a]<lo[a];}
            if(!high&&!low)break;
            struct Edge {double d=1e50;int i=-1,t=0;};
            Edge e[3][3],x,y;
            for(int i:pairs) {
                int old=id(s,i),a=old/2;
                double prev=logits?cost(i,old):0;
                for(int t:opts[i])if(t/2!=a){
                    double d=cost(i,t)-prev;
                    if(d<e[a][t/2].d)e[a][t/2]={d,i,t};
                }
            }
            double best=1e40;
            for(int a=0;a<3;++a)if(k[a]>lo[a]&&(!high||k[a]>hi[a]))
                for(int b=0;b<3;++b)if(b!=a&&k[b]<hi[b]){
                    int c=3-a-b;
                    double penalty=low&&k[b]>=lo[b]?1e6:0;
                    if(!high&&penalty)continue;
                    if(penalty+e[a][b].d<best){
                        best=penalty+e[a][b].d;x=e[a][b];y={};
                    }
                    double d=penalty+e[a][c].d+e[c][b].d+.2;
                    if(d<best){best=d;x=e[a][c];y=e[c][b];}
                }
            if(x.i<0)return false;
            for(auto h:{x,y})if(h.i>=0){
                --k[id(s,h.i)/2]; ++k[h.t/2]; put(s,h.i,h.t);
            }
        }
        if(runs){
            int v=0;
            for(int it=0;it<4*n&&!rnanvil::check_consec_ok(s,p.con.max_consec,&v);++it){
                vector<int> bad;
                for(int i=0;i<n;++i)if(!p.locked[i]&&!rnanvil::consec_ok_at(s,i,p.con.max_consec))
                    bad.push_back(site(i));
                if(bad.empty())return false;
                int i=pick(rng,bad);
                string cand=s;
                if(pt[i]<0)put(cand,i,rng()%4);
                else {
                    int t=pick(rng,opts[i]),a=id(s,i)/2;
                    put(cand,i,t);
                    if(t/2!=a){
                        vector<std::pair<int,int>> donors;
                        for(int j:pairs)if(id(s,j)/2==t/2)
                            for(int b:opts[j])if(b/2==a)donors.emplace_back(j,b);
                        if(donors.empty())continue;
                        auto [j,b]=pick(rng,donors);put(cand,j,b);
                    }
                }
                int next;
                rnanvil::check_consec_ok(cand,p.con.max_consec,&next);
                if(next<=v)s.swap(cand);
            }
        }
        return legal(s);
    }
    string project(const Soft& logits,RNG& rng) const {
        string s=p.begin_seq;
        for(int i:free)s[i]=code_base(std::max_element(logits[i].begin(),logits[i].end())-logits[i].begin());
        for(int i:pairs){
            double mx=-1e60;
            for(int t:opts[i]){
                double q=logits[i][base_code(bases[t][0])]+logits[pt[i]][base_code(bases[t][1])];
                if(q>mx){put(s,i,t);mx=q;}
            }
        }
        if(!repair(s,rng,&logits))return {};
        return s;
    }
    string opening(RNG& rng,int variant) const {
        Soft z(n);
        std::normal_distribution<double> normal;
        for(int i:free) {
            for(double& d:z[i])d=normal(rng);
            z[i][0]+=variant%4==0?10:variant%4==1?2:1;
            if(variant%4==2)z[i][1]+=1;
        }
        for(auto& helix:helices){
            bool pur=rng()%2;
            for(int i:helix){
                int j=pt[i];
                for(int a:{i,j})for(double& v:z[a])v=normal(rng)*.65;
                double bias=(variant%5==0?0:2.1)*(difficulty[i]-1.5)+.6;
                if(!tk)bias+=.6;
                for(int a:{i,j}){
                    z[a][1]+=bias+.45; z[a][2]+=bias-.45;
                    if(variant%3!=0){
                        bool left=(a==i)==pur;
                        z[a][left?0:3]+=1.35;z[a][left?2:1]+=1.35;
                    }
                }
            }
        }
        return project(z,rng);
    }
};

// Smooth squared positive part, linearly continued at radius r.
inline double hinge(double v,double r,double w,double& derivative){
    if(v<=0)return 0;
    derivative+=w*min(1.,v/r);
    return w*(v<r?.5*v*v/r:v-.5*r);
}
struct Score {
    int bp=1000000;
    double loss=1e90,gap=1e90,margin=-1,defect=0,boundary=1e90;
    vector<int> pred;
    bool better(const Score& b)const {
        return bp!=b.bp?bp<b.bp:loss<b.loss;
    }
};
inline int edge(int i,int j,int n){return min(i,j)*n+max(i,j);}
// Pure function of the posteriors for fixed margins and weights. Missing
// pairs retain leverage through a log penalty even far below threshold.
inline double objective(const Problem& a,const Matrix& p,Matrix* grad,double aim,
                        const vector<int>* active=nullptr,double* margin=nullptr) {
    const int n=a.n;
    const auto& t=a.pt;
    if(grad)grad->assign(n*n,0.);
    double loss=0,mm=1;
    for(int i:a.pairs){
        int j=t[i],q=i*n+j;
        double v=p[q],z=v+1e-130;
        double w=active&&(*active)[i]!=j?1.6:1.;
        double d=0;
        loss+=hinge(std::log((aim+1e-130)/z),.55,w,d);
        if(grad)(*grad)[q]-=d/z;
        mm=min(mm,v-.15);
    }
    for(int i=0;i<n;++i)for(int j=i+4;j<n;++j){
        int q=i*n+j;
        double v=p[q];
        if(v<=.065||t[i]==j)continue;
        double d=0;
        // Low weight for isolated off-target pairs with no chance of
        // surviving helix filtering. The smooth gate depends on both
        // adjacent posteriors, so include both of their derivatives.
        double w=1;
        int l=i&&j+1<n?q-n+1:-1,h=j-i>=6?q+n-1:-1;
        if(a.tk&&t[i]<0&&t[j]<0){
            double b=(l>=0?p[l]:0)+(h>=0?p[h]:0);
            double f=b*b/(b*b+.018);
            w=.04+.96*f;
            if(grad){
                double dummy=0;
                double g=.96*2*b*.018/((b*b+.018)*(b*b+.018))*hinge(v-.12,.12,2.6,dummy);
                if(l>=0)(*grad)[l]+=g;
                if(h>=0)(*grad)[h]+=g;
            }
        }
        loss+=hinge(v-.12,.12,2.6*w,d);
        for(int b:{i,j})if(t[b]>=0) {
            int z=edge(b,t[b],n);
            double e=0;
            double c=v-p[z]+.025;
            // Gate the competition loss below theta to avoid forcing
            // currently tiny targets above all tiny alternatives.
            double u=min(1.,(v-.065)/.065),f=u*u*(3-2*u);
            double cost=hinge(c,.10,1.35,e);
            loss+=cost*f;
            d+=e*f+cost*(6*u*(1-u)/.065);
            if(grad)(*grad)[z]-=e*f;
        }
        if(grad)(*grad)[q]+=d;
    }
    if(margin)*margin=mm;
    return loss;
}

// Late-stage surrogate. An off-target pair loses a mutual-best contest
// if blocked at *either* end. For two unpaired bases, use the weaker
// probability in the strongest adjacent stack. Piecewise C1 penalties
// vanish in the interior of the desired region.
inline double boundary_loss(const Problem& a,const Matrix& p,Matrix* grad,double margin) {
    const auto& t=a.pt;
    int n=a.n;
    if(grad)grad->assign(n*n,0.);
    double loss=0;
    for(int i:a.pairs){
        int q=i*n+t[i];
        double z=p[q]+1e-130,d=0;
        loss+=hinge(std::log((.15+margin)/z),.075,1,d);
        if(grad)(*grad)[q]-=d/z;
    }
    for(int i=0;i<n;++i)for(int j=i+4;j<n;++j) {
        int q=i*n+j;
        if(p[q]<=.15-margin||t[i]==j)continue;
        int winner=-1;
        double threshold=.15;
        if(t[i]>=0||t[j]>=0) {
            for(int b:{i,j})if(t[b]>=0) {
                int other=edge(b,t[b],n);
                if(p[other]>threshold){threshold=p[other];winner=other;}
            }
        } else {
            int l=i&&j+1<n?q-n+1:-1,h=j-i>=6?q+n-1:-1;
            double left=l>=0?p[l]:0,right=h>=0?p[h]:0;
            if(max(left,right)<=.15-margin)continue;
            if(max(left,right)<p[q])q=left>=right?l:h;
        }
        double d=0;
        loss+=hinge(p[q]-threshold+margin,.012,4.,d);
        if(grad){
            (*grad)[q]+=d;
            if(winner>=0)(*grad)[winner]-=d;
        }
    }
    return loss;
}

struct Eval {
    Forward f;
    Matrix prob;
    Score score(const Problem& a,const Params& P,const string& s) {
        Score q;
        if(a.tk){
            f.run(P,s);
            q.pred=rnanvil::threshknot_pt(f.hits,a.n);
            prob=f.dense(a.n);
            q.loss=objective(a,prob,nullptr,.181,nullptr,&q.margin);
            q.gap=max(0.,-q.margin);
            q.boundary=boundary_loss(a,prob,nullptr,.003);
            // Alternative acceptance cost for late search. A competing
            // pair blocked by either endpoint cannot be chosen in round 1.
            for(int i:a.pairs){
                double p=prob[i*a.n+a.pt[i]];
                if(p<.166)q.defect+=std::log(.166/(p+1e-130));
            }
            for(auto [i1,j1,v]:f.hits)if(v>.135){
                int i=i1-1,j=j1-1;
                if(a.pt[i]==j)continue;
                double block=.135;
                for(int u:{i,j})if(a.pt[u]>=0)
                    block=max(block,prob[edge(u,a.pt[u],a.n)]-.012);
                double risk=max(0.,v-block);
                if(q.pred[i]==j)q.defect+=.17+2*risk;
                else if(a.pt[i]>=0||a.pt[j]>=0) q.defect+=.9*risk;
            }
        } else {
            double best=P.viterbi_fold_exact(s,q.pred,f.vit);
            double target=P.target_score(s,a.pt);
            q.gap=max(0.,best-target);
            q.loss=q.gap;
            // -log probability of the exact target structure breaks ties
            // between equal Viterbi gaps and discourages near-optimal decoys.
            q.defect=f.run(P,s,1.1)-target;
        }
        q.bp=rnanvil::bp_distance(q.pred,a.pt);
        return q;
    }
};

// Expected target count barriers, plus a penalty on noncanonical mass.
inline double quota_loss(const Problem& a,const Soft& x,Soft& grad) {
    Row count{},d{};
    double loss=0;
    for(int i:a.pairs) for(int t=0;t<6;++t){
        int b=base_code(bases[t][0]),c=base_code(bases[t][1]);
        count[t/2]+=x[i][b]*x[a.pt[i]][c];
    }
    for(int k=0;k<3;++k){
        double v=count[k]-std::clamp(count[k],double(a.lo[k]),double(a.hi[k]));
        double w=5./max(1.,std::sqrt(a.pairs.size()));
        loss+=.5*w*v*v-.35*count[k];
        d[k]=v*w-.35;
    }
    for(int i:a.pairs) for(int t=0;t<6;++t){
        int b=base_code(bases[t][0]),c=base_code(bases[t][1]);
        grad[i][b]+=d[t/2]*x[a.pt[i]][c];
        grad[a.pt[i]][c]+=d[t/2]*x[i][b];
    }
    return loss;
}
} // namespace efadj
