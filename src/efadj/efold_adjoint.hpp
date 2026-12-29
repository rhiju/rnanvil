#pragma once
#include "engine_efold.hpp"
#include <array>
#include <numeric>
#if (defined(__SSE__) || defined(__x86_64__)) && !defined(__EMSCRIPTEN__)
#include <immintrin.h>
#endif
#include <type_traits>

// All public indices are zero based. Pair arrays are dense, upper triangular,
// with row stride n. No projection or normalization in the differentiable map.
namespace efadj {
using Params = rnanvil::EternaFoldParams;
using Hits = std::vector<std::tuple<int,int,double>>;
using Row = std::array<double,4>;
using Soft = std::vector<Row>;
using Matrix = std::vector<double>;

inline Soft one_hot(const std::string& s, double off=0) {
    Soft x(s.size());
    for (size_t i=0; i<s.size(); ++i) {
        int a=rnanvil::base_code(s[i]);
        if (a<0) throw std::invalid_argument("Expected ACGU sequence");
        x[i].fill(off);
        x[i][a]=1-3*off;
    }
    return x;
}
inline void clamp(Soft& x, const std::string& fixed) {
    if (x.size()!=fixed.size()) throw std::invalid_argument("lock length");
    for (size_t i=0; i<x.size(); ++i) if (fixed[i]!='.') {
        x[i]={};
        x[i].at(rnanvil::base_code(fixed[i]))=1;
    }
}

// Raw partials w.r.t. scaled factors at one pair. ai,bi are inward
// (i,j,i+1,j-1), ao,bo outward (j,i,j+1,i-1). bl,br,ii include sg.
struct Local {
    double bp, ai, bi, st, ao, bo, bl, br, ii;
};
struct Result {
    Matrix p;
    Soft dx;
    std::vector<Local> local; // opt-in
    double logZ=0, sc=0;
    int attempts=0;
    bool extended=false;
};

template<class R> struct Dual {
    R v,d;
    Dual() = default;
    Dual(R v, R d=0):v(v),d(d){}
    Dual operator+(Dual b) const {return {v+b.v,d+b.d};}
    Dual operator*(Dual b) const {return {v*b.v,d*b.v+v*b.d};}
    Dual operator*(R b) const {return {v*b,d*b};}
    Dual& operator+=(Dual b) {v+=b.v; d+=b.d; return *this;}
};
template<class R> inline R val(Dual<R> a){return a.v;}
template<class R> inline R val(R a){return a;}
template<class R> inline Dual<R> inv(Dual<R> a){return {1/a.v,-(a.d/a.v)/a.v};}
template<class R> inline R inv(R a){return 1/a;}

// Contract a constant four-index tensor with two adjacent nucleotide
// distributions on each side. Cache the contraction of the left edge
// once per row, and sum its cotangent before differentiating that edge.
struct Edges {
    struct Terms { double a,b,s; };
    Terms f[5][5],df[5][5];
    bool outward;
    int left,neigh;
    const Params& P;
    const Soft& x;
    Soft& dx;
    Edges(int i,bool rev,const Params& p,const Soft& x,Soft& dx):
        df{},outward(rev),left(i),neigh(i+(rev?-1:1)),P(p),x(x),dx(dx) {
        left_contract<false>();
    }
    template<bool back> void left_contract(){
        bool end=neigh<0;
        for(int j=0;j<4;++j) for(int l=0;l<5;++l) {
            Terms t{};
            for(int i=0;i<4;++i) for(int k=end?4:0;k<(end?5:4);++k){
                double a=outward?P.pf_A[j][i][l][k]:P.pf_A[i][j][k][l];
                double b=outward?P.pf_B[j][i][l][k]:P.pf_B[i][j][k][l];
                double s=outward?0:P.pf_st[i][j][k][l];
                double z=end?1:x[neigh][k];
                if constexpr(back){
                    auto g=df[j][l];
                    double q=g.a*a+g.b*b+g.s*s;
                    dx[left][i]+=q*z;
                    if(!end) dx[neigh][k]+=q*x[left][i];
                } else {
                    double q=x[left][i]*z;
                    t.a+=q*a; t.b+=q*b; t.s+=q*s;
                }
            }
            if constexpr(!back) f[j][l]=t;
        }
    }
    template<bool back> Terms right(int j,Terms g={}) {
        int h=j+(outward?1:-1);
        bool end=h==int(x.size());
        Terms out{};
        for(int b=0;b<4;++b) for(int l=end?4:0;l<(end?5:4);++l) {
            double z=end?1:x[h][l],w=x[j][b]*z;
            auto t=f[b][l];
            if constexpr(back){
                double q=g.a*t.a+g.b*t.b+g.s*t.s;
                dx[j][b]+=q*z;
                if(!end) dx[h][l]+=q*x[j][b];
                auto& a=df[b][l];
                a.a+=w*g.a; a.b+=w*g.b; a.s+=w*g.s;
            } else {
                out.a+=w*t.a; out.b+=w*t.b; out.s+=w*t.s;
            }
        }
        return out;
    }
};

template<class R> struct Factors {
    R bp,ai,bi,st,ao,bo,bl,br,ii;
};
template<class R> inline Factors<R> lookup(const Params::PFScaleTables<R>& t,
                                           int a,int b,int c,int d,int e,int f) {
    return {t.bp[a][b],t.A[a][b][c][d],t.B[a][b][c][d],t.st[a][b][c][d],
            t.A[b][a][f][e],t.B[b][a][f][e],t.bul_i[c],t.bul_i[d],t.in11_f[c][d]};
}
template<bool back,class R>
inline Factors<R> soft_cell(const Params::PFScaleTables<R>& t,int i,int j,Edges& in,Edges& out,
                            const Soft& x,Soft& dx,Local g={}) {
    auto l=in.right<back>(j,{g.ai,g.bi,g.st});
    auto r=out.right<back>(j,{g.ao,g.bo,0});
    Factors<R> q{0,l.a,l.b,l.s,r.a,r.b,0,0,0};
    for(int a=0;a<4;++a) {
        if constexpr(back){
            dx[i+1][a]+=g.bl*t.bul_i[a];
            dx[j-1][a]+=g.br*t.bul_i[a];
        } else {
            q.bl+=x[i+1][a]*t.bul_i[a];
            q.br+=x[j-1][a]*t.bul_i[a];
        }
        for(int b=0;b<4;++b){
            if constexpr(back) {
                dx[i][a]+=g.bp*t.bp[a][b]*x[j][b];
                dx[j][b]+=g.bp*t.bp[a][b]*x[i][a];
                dx[i+1][a]+=g.ii*t.in11_f[a][b]*x[j-1][b];
                dx[j-1][b]+=g.ii*t.in11_f[a][b]*x[i+1][a];
            } else {
                q.bp+=x[i][a]*x[j][b]*t.bp[a][b];
                q.ii+=x[i+1][a]*x[j-1][b]*t.in11_f[a][b];
            }
        }
    }
    return q;
}

// At a vertex only the selected entries on the other axes survive.
// When bp=0 all terms except g.bp vanish, but g.bp need not vanish.
template<class R> inline void corner_back(const Params::PFScaleTables<R>& t,int i,int j,
                      const int* s,Soft& dx,Local g,bool zero) {
    int a=s[i],b=s[j],c=s[i+1],d=s[j-1],e=s[i-1],f=s[j+1];
    for(int z=0;z<4;++z) {
        dx[i-1][z]+=g.bp*t.bp[z][b];
        dx[j-1][z]+=g.bp*t.bp[a][z];
    }
    if(zero) return;
    auto inner=[&](int a,int b,int c,int d){
        return g.ai*t.A[a][b][c][d]+g.bi*t.B[a][b][c][d]+g.st*t.st[a][b][c][d];
    };
    auto outer=[&](int b,int a,int f,int e){
        return g.ao*t.A[b][a][f][e]+g.bo*t.B[b][a][f][e];
    };
    for(int z=0;z<4;++z) {
        dx[i-1][z]+=inner(z,b,c,d)+outer(b,z,f,e);
        dx[j-1][z]+=inner(a,z,c,d)+outer(z,a,f,e);
        dx[i][z]+=inner(a,b,z,d)+g.bl*t.bul_i[z]+g.ii*t.in11_f[z][d];
        dx[j-2][z]+=inner(a,b,c,z)+g.br*t.bul_i[z]+g.ii*t.in11_f[c][z];
        if(e<4) dx[i-2][z]+=outer(b,a,f,z);
        if(f<4) dx[j][z]+=outer(b,a,z,e);
    }
}

// The single-loop convolution and its transpose. Work across adjacent
// columns for SIMD, sharing sg over a block of independent output cells.
// Zero padding makes the same stencil valid at the diagonal and boundaries.
template<int dir,class R,class V>
inline void loops(const Params::PFScaleTables<R>& t,int w,int n,int i,V* src,V* dst) {
    constexpr int block=64/ (sizeof(V)/sizeof(R));
    int last=std::min(30,dir==1?n-i-6:i-2);
    for(int j=i+4;j<=n;j+=block){
        V accum[block]={};
        int lim=dir==1?std::min(last,j+block-i-7):last;
        for(int l=0;l<=lim;++l) {
            const V* row=src+(i+dir*(1+l))*w+j-dir;
            for(int r=0;r<=30-l;++r){
                const R a=t.sg[l][r];
                const V* p=row-dir*r;
                #pragma omp simd
                for(int k=0;k<block;++k) accum[k]+=p[k]*a;
            }
        }
        for(int k=0;k<std::min(block,n-j+1);++k) dst[j+k]+=accum[k];
    }
}

template<class R,bool D> class Workspace {
    using V=std::conditional_t<D,Dual<R>,R>;
    Params::PFWS<V> ws;
    Params::PFScaleTables<R> t;
    std::vector<V> y,mt;
    std::vector<Factors<R>> soft;
public:
    Workspace()=default;
    Workspace(const Workspace&)=delete;
    Workspace& operator=(const Workspace&)=delete;
    Workspace(Workspace&&)=default;

    template<bool S> int run(const Params& P, const Soft& x, const std::string& seq,
                const Matrix& g, Result& res, double sc, bool keep) {
        const int n=S?x.size():seq.size();
        ws.ensure(n);
        t.build(P,sc,n);
        if constexpr(std::is_same_v<R,long double>) {
            // PFScaleTables normally exponentiates in double.
            for(int k=0;k<n;++k) t.hp[k]=std::exp((R)P.hp.at(k)-(R)sc*k);
        }
        res.sc=sc;
        res.p.assign(size_t(n)*n,0);
        if constexpr(D) {
            res.dx.assign(n,{});
            if(keep) res.local.assign(size_t(n)*n,{});
        }
        auto& dx=res.dx;
        std::fill(ws.mem.begin(),ws.mem.end(),V(0));
        y.assign(ws.plane,V(0)); mt.resize(ws.plane);
        if constexpr(S) soft.resize(size_t(n)*n);
        const int w=ws.w;
        V *B=ws.B,*C=ws.C,*M=ws.M,*dM=ws.dM,*dC=ws.dC,*dB=ws.dB;
        V *O=ws.O.data(),*T=ws.T.data(),*E=ws.E.data(),*dE=ws.dE.data();
        V *tmp=ws.tmp.data(),*dt=ws.dt_buf.data(),*Y=y.data()+32;
        int* s=ws.s.data();
        if constexpr(!S){
            s[0]=s[n+1]=4;
            for(int i=1;i<=n;++i) s[i]=rnanvil::base_code(seq[i-1]);
        }
        auto reset=[&](){
            std::fill(O,O+n+2,V(0)); std::fill(T,T+n+2,V(0));
        };
        auto cell=[&](int i,int j) {
            if constexpr(S) return soft[(i-1)*n+j-1];
            else return lookup(t,s[i],s[j],s[i+1],s[j-1],s[i-1],s[j+1]);
        };
        auto pair_factor=[&](R b,int pos)->V{
            if constexpr(D) return {b,b*g[pos]};
            else return b;
        };
        const R high=std::numeric_limits<R>::max()*R(1e-55);
        reset();
        E[n+1]=1;
        for(int i=n;i>=1;--i) {
            int k=i*w,h=k+w;
            if constexpr(S) if(i+4<=n) {
                Edges in(i-1,false,P,x,dx),out(i-1,true,P,x,dx);
                for(int j=i+4;j<=n;++j)
                    soft[(i-1)*n+j-1]=soft_cell<false>(t,i-1,j-1,in,out,x,dx);
            }
            loops<1>(t,w,n,i,B,Y+k);
            V ext=E[i+1]*t.e;
            for(int j=i+4;j<=n;++j) {
                int a=k+j,b=h+j-1;
                auto f=cell(i,j);
                V q=Y[a]+V(t.hp[j-i-1])+B[b+w]*f.bl+B[b-1]*f.br+B[b+w-1]*f.ii;
                Y[a]=q; mt[a]=T[j-1];
                V inside=q*f.bi+C[b]*f.st+T[j-1]*(t.mb*f.ai);
                V c=inside*pair_factor(f.bp,(i-1)*n+j-1);
                C[a]=c; B[a]=c*f.bo;
                tmp[j]=c*(t.mp*f.ao);
                ext+=tmp[j]*t.expair*E[j+1];
            }
            E[i]=ext;
            if(!(val(ext)<high)) return 1;
            if(!(val(ext)>1/high)) return -1;
            V cum=0;
            for(int j=i+4;j<=n;++j) {
                cum=cum*t.u+tmp[j];
                O[j]=O[j]*t.u+cum;
                T[j]=T[j]*t.u;
            }
            for(int j=i+4;j<=n-5;++j) {
                V b=tmp[j];
                if(val(b)==0) continue;
                const V* src=M+(j+1)*w;
                #pragma omp simd
                for(int r=j+5;r<=n;++r) T[r]+=src[r]*b;
            }
            for(int j=i+4;j<=n;++j) M[k+j]=O[j]+T[j];
        }
        res.logZ=std::log(val(E[1]))+sc*n;
        std::fill(dE,dE+n+2,V(0));
        dE[1]=inv(E[1]);
        reset();
        for(int i=1;i<=n;++i) {
            int k=i*w,h=k+w;
            dE[i+1]+=dE[i]*t.e;
            V cum=0;
            for(int j=n;j>=i+4;--j){
                O[j]+=dM[k+j]; T[j]+=dM[k+j];
                cum=cum*t.u+O[j]; dt[j]=cum;
                O[j]=O[j]*t.u;
            }
            // Previous rows of Y now hold dY. Special bulges and 1x1
            // contributions have already been scattered into dB.
            loops<-1>(t,w,n,i,Y,dB+k);
            for(int j=i+4;j<=n;++j) {
                int a=k+j,b=h+j-1,pos=(i-1)*n+j-1;
                auto f=cell(i,j);
                V c=C[a],z=c*(t.mp*f.ao);
                V de=dE[i]*t.expair;
                V db=dt[j]+de*E[j+1];
                dE[j+1]+=de*z;
                const V* src=M+(j+1)*w;
                V* dst=dM+(j+1)*w;
                if constexpr(D) {
                    R u=0,v=0;
                    if(z.v==0) {
                        #pragma omp simd reduction(+:u,v)
                        for(int r=j+5;r<=n;++r) {
                            u+=T[r].v*src[r].v;
                            v+=T[r].d*src[r].v+T[r].v*src[r].d;
                        }
                    } else {
                        #pragma omp simd reduction(+:u,v)
                        for(int r=j+5;r<=n;++r) {
                            const auto& tr=T[r]; const auto& m=src[r];
                            u+=tr.v*m.v;
                            v+=tr.d*m.v+tr.v*m.d;
                            dst[r].v+=tr.v*z.v;
                            dst[r].d+=tr.d*z.v+tr.v*z.d;
                        }
                    }
                    db+=V(u,v);
                } else if(f.bp!=0) {
                    R u=0;
                    #pragma omp simd reduction(+:u)
                    for(int r=j+5;r<=n;++r) {
                        u+=T[r]*src[r]; dst[r]+=T[r]*z;
                    }
                    db+=u;
                }
                V dc=dC[a]+dB[a]*f.bo+db*(t.mp*f.ao);
                double p=val(dc)*val(c);
                if(!std::isfinite(p)||p>1.00001||p< -0.01) return 1;
                res.p[pos]=p;
                V dd=dc*pair_factor(f.bp,pos),dy=dd*f.bi;
                if constexpr(D) {
                    V inside=Y[a]*f.bi+C[b]*f.st+mt[a]*(t.mb*f.ai);
                    V arm=dc*inside;
                    Local l{double(arm.d+arm.v*g[pos]),double((dd*mt[a]*t.mb).d),
                            double((dd*Y[a]).d),double((dd*C[b]).d),
                            double((db*c*t.mp).d),double((dB[a]*c).d),
                            double((dy*B[b+w]).d),double((dy*B[b-1]).d),
                            double((dy*B[b+w-1]).d)};
                    if constexpr(S) {
                        // Reuse space occupied by the factors after the row.
                        soft[pos]={l.bp,l.ai,l.bi,l.st,l.ao,l.bo,l.bl,l.br,l.ii};
                    } else corner_back(t,i,j,s,dx,l,f.bp==0);
                    if(keep) res.local[pos]=l;
                }
                Y[a]=dy;
                tmp[j]=dd*(t.mb*f.ai);
                dC[b]+=dd*f.st;
                dB[b+w]+=dy*f.bl; dB[b-1]+=dy*f.br; dB[b+w-1]+=dy*f.ii;
            }
            if constexpr(D && S) if(i+4<=n) {
                Edges in(i-1,false,P,x,dx),out(i-1,true,P,x,dx);
                for(int j=i+4;j<=n;++j){
                    auto l=soft[(i-1)*n+j-1];
                    soft_cell<true>(t,i-1,j-1,in,out,x,dx,
                       {double(l.bp),double(l.ai),double(l.bi),double(l.st),double(l.ao),
                        double(l.bo),double(l.bl),double(l.br),double(l.ii)});
                }
                in.left_contract<true>(); out.left_contract<true>();
            }
            for(int j=i+4;j<=n;++j) T[j]=T[j]*t.u;
            for(int j=i+11;j<=n;++j) T[j-1]+=tmp[j];
        }
        if constexpr(D) for(auto& r:dx) for(double z:r) if(!std::isfinite(z)) return 1;
        return 0;
    }
};

// Bind one workspace to one immutable parameter set. Run one Engine per
// thread. Supply g for a single mixed pass, or omit it for probabilities.
class Engine {
    const Params& P;
    Workspace<double,false> fwd;
    Workspace<double,true> adj;
    template<bool S,bool D> Result calc(const Soft& x,const std::string& seq,
                                          const Matrix& g,bool keep,bool wide) {
        Params::FTZGuard ftz;
        const int n=S?x.size():seq.size();
        if(n<1 || n>8192 || (D && g.size()!=size_t(n)*n))
            throw std::invalid_argument("bad sequence or upstream dimensions");
        Result res;
        double sc=S?0.42:Params::estimate_initial_sc(seq);
        double lo=-1,hi=3;
        if(!wide) for(int it=0;it<6;++it) {
            ++res.attempts;
            int rc;
            if constexpr(D) rc=adj.template run<S>(P,x,seq,g,res,sc,keep);
            else rc=fwd.template run<S>(P,x,seq,g,res,sc,keep);
            if(rc==0) return res;
            if(rc>0) {lo=sc; sc=std::min(sc+0.32,(sc+hi)/2);}
            else {hi=sc; sc=std::max(sc-0.32,(sc+lo)/2);}
        }
        // 80-bit exponent range handles even highly heterogeneous inputs
        // in the supported puzzle range. Never return a nonfinite gradient.
        Workspace<long double,D> fallback;
        res.extended=true; ++res.attempts;
        if(fallback.template run<S>(P,x,seq,g,res,0.65,keep)!=0)
            throw std::overflow_error("outside extended range");
        return res;
    }
public:
    explicit Engine(const Params& P):P(P) {
        if(!P.loaded) throw std::invalid_argument("load EternaFold parameters first");
    }
    Result discrete(const std::string& s,const Matrix& g={},bool local=false,bool wide=false){
        if(s.find_first_not_of("ACGU")!=std::string::npos) throw std::invalid_argument("expected ACGU");
        if(g.empty()) return calc<false,false>({},s,g,false,wide);
        return calc<false,true>({},s,g,local,wide);
    }
    Result relaxed(const Soft& x,const Matrix& g={},const std::string& fixed={},
                   bool local=false,bool wide=false) {
        Soft z;
        if(!fixed.empty()){z=x; clamp(z,fixed);}
        const auto& u=fixed.empty()?x:z;
        if(g.empty()) return calc<true,false>(u,{},g,false,wide);
        auto r=calc<true,true>(u,{},g,local,wide);
        for(size_t i=0;i<fixed.size();++i) if(fixed[i]!='.') r.dx[i]={};
        return r;
    }
};

// A reusable discrete evaluator. PFWS may contain nonzero adjoints in cells
// that were noncanonical in the last call but canonical in the new sequence.
struct Forward {
    Params::PFWS<double> ws;
    Params::ViterbiWS64 vit;
    Hits hits;
    double run(const Params& P,const std::string& s,double cutoff=0) {
        ws.adjoint_dirty=true;
        return P.posteriors_impl<double>(s,hits,ws,cutoff,0.0);
    }
    Matrix dense(int n) const {
        Matrix p(n*n);
        for(auto [i,j,v]:hits) p[(i-1)*n+j-1]=v;
        return p;
    }
};
} // namespace efadj

namespace efadj {
// Map the raw per-instance mixed partials to log-energy tables. Entries
// sharing a fitted parameter (e.g. reversed stacks) should be summed.
struct EnergyGrad {
    double bp[4][4]{},hc[4][4]{},stack[4][4][4][4]{},mm[4][4][4][4]{};
    double dl[4][4][4]{},dr[4][4][4]{},bul[4]{},in11[4][4]{};
};
inline EnergyGrad energy_gradient(const Params& P,const Soft& x,const Result& res) {
    const int n=x.size();
    if(res.local.size()!=x.size()*x.size()) throw std::invalid_argument("need local=true");
    EnergyGrad dg;
    Params::PFScaleTables<double> t;
    t.build(P,res.sc,n);
    for(int i=0;i<n;++i) for(int j=i+4;j<n;++j) {
        auto q=res.local[i*n+j];
        for(int a=0;a<4;++a){
            dg.bul[a]+=(x[i+1][a]*q.bl+x[j-1][a]*q.br)*t.sg[1][0]*std::exp(P.bul[a]);
            for(int b=0;b<4;++b) {
                double w=x[i][a]*x[j][b];
                dg.bp[a][b]+=w*q.bp*t.bp[a][b];
                dg.in11[a][b]+=x[i+1][a]*x[j-1][b]*q.ii*t.sg[1][1]*std::exp(P.in11[a][b]);
                if(!w) continue;
                auto add=[&](int a,int b,int u,int v,double ga,double gb,double gs) {
                    bool left=u==n,right=v<0;
                    for(int c=left?4:0;c<(left?5:4);++c)
                        for(int d=right?4:0;d<(right?5:4);++d){
                            double p=w*(left?1:x[u][c])*(right?1:x[v][d]);
                            double A=p*ga*t.A[a][b][c][d],B=p*gb*t.B[a][b][c][d];
                            dg.hc[a][b]+=A+B;
                            if(!left) dg.dl[a][b][c]+=A;
                            if(!right) dg.dr[a][b][d]+=A;
                            if(!left&&!right){
                                dg.stack[a][b][c][d]+=p*gs*t.st[a][b][c][d];
                                dg.mm[a][b][c][d]+=B;
                            }
                        }
                };
                add(a,b,i+1,j-1,q.ai,q.bi,q.st);
                add(b,a,j+1,i-1,q.ao,q.bo,0);
            }
        }
    }
    return dg;
}
}
