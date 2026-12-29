// Standalone, single-process benchmark. Use separate processes for different IDs.
#include "solver_ef_construct.hpp"
#include <fstream>
#include <iostream>
#include <sstream>

using namespace rnanvil;

// Check local optima independently of the search and folding engine.
static void self_test(EngineHub& hub) {
    using namespace ef_construct;
    auto check=[](bool ok) {
        if (!ok) throw std::runtime_error("ef_construct self-test failed");
    };
    check(hub.ef.loaded);
    std::atomic<bool> stop(false);
    SolveOutcome out;
    for (std::string t:{"((...))","((....))","((.....))","((.(...).))","((.(...)..))",
                        "((..(...)..))","(((...).))","((.(...)))","((...).(...))","(...).(...)"}) {
        auto p=build_puzzle("test","","EternaFold",t,"SHAPE,0","","","");
        auto g=TargetGraph::build(p);
        Builder b(p,g,hub,now_sec()+10,stop,0,1,out);
        check(b.prepare());
        std::string s(p.n,'A');
        for (auto [i,j]:g.pairs_0) b.put(s,i,i%6);
        for (int i=-1;i<p.n;++i) if (i<0 || g.pt0[i]>i) b.loop(s,i,false);
        double opt=b.score(s,g.pt0);
        for (int m=0;m<(1<<(g.unpaired_0.size()*2));++m) {
            for (int u=0;u<int(g.unpaired_0.size());++u)
                s[g.unpaired_0[u]]=code_base((m>>(u*2))&3);
            check(b.score(s,g.pt0)<=opt+1e-7);
        }
    }
    for (int k=0;k<4;++k) {
        auto p=build_puzzle("test","",k%2?"EternaFold":"LinearFoldE","(((((...)))))",
                            "SHAPE,0,CONSECUTIVE_G,3,CONSECUTIVE_U,2","","","");
        if (k>=2) {
            p.locked[2]=p.locked[8]=true;
            p.begin_seq[2]='G'; p.begin_seq[8]='A';
        }
        auto g=TargetGraph::build(p);
        Builder b(p,g,hub,now_sec()+10,stop,0,1,out);
        check(b.prepare());
        std::map<Counts,double> brute;
        double constant=hub.ef.ep+hub.ef.hp[3];
        for (int m=0;m<7776;++m) { // 6^5 oriented stems
            std::string s(p.n,'A');
            Counts c{};
            int v=m;
            for (auto [i,j]:g.pairs_0) { b.put(s,i,v%6); ++c[v%6/2]; v/=6; }
            if (!b.legal(s)) continue;
            b.loop(s,4,false);
            double sc=b.score(s,g.pt0)-constant;
            if (!brute.count(c) || sc>brute[c]) brute[c]=sc;
        }
        check(!brute.empty());
        for (auto [c,opt]:brute) {
            std::string s(p.n,'A');
            double v=b.stem(0,c,&s);
            b.loop(s,4,false);
            check(b.legal(s) && std::abs(v-opt)<1e-7);
            check(std::abs(b.score(s,g.pt0)-constant-opt)<1e-7);
        }
    }
    // Stress the constructor alone, without allocating a Viterbi workspace.
    for (int n:{1058,2000,4000}) for (bool many:{false,true}) {
        int r=(n-4)/2;
        std::string t;
        if (many) {
            while (int(t.size())+10<=n) t+="(((....)))";
            t.resize(n,'.');
        } else t=std::string(r,'(')+"...."+std::string(r,')');
        auto p=build_puzzle("test","","LinearFoldE",t,"SHAPE,0,GC,7","","","");
        auto g=TargetGraph::build(p);
        Builder b(p,g,hub,now_sec()+10,stop,0,1,out);
        check(b.prepare() && b.legal(b.build(0)));
    }
    std::cout<<"ef_construct self-test passed\n";
}

int main(int argc,char** argv) {
    if (argc==2 && std::string(argv[1])=="--self-test") {
        EngineHub hub;
        hub.init_default();
        self_test(hub);
        return 0;
    }
    std::string csv,tsv,id;
    int seed=17;
    double seconds=15;
    bool polish=false;
    for (int i=1;i<argc;++i) {
        std::string key=argv[i];
        if (key=="--polish-only") { polish=true; continue; }
        if (++i==argc) return 2;
        if (key=="--csv") csv=argv[i];
        else if (key=="--init-tsv") tsv=argv[i];
        else if (key=="--ids") id=argv[i];
        else if (key=="--seconds") seconds=std::stod(argv[i]);
        else if (key=="--seed") seed=std::stoi(argv[i]);
        else return 2;
    }
    if (csv.empty()) {
        std::cerr<<"Supply --csv FILE [--init-tsv FILE] [--ids ID] [--seconds S] [--seed K] [--polish-only]\n";
        return 2;
    }
    std::map<std::string,std::vector<std::string>> init;
    if (!tsv.empty()) {
        std::ifstream in(tsv);
        if (!in) return 2;
        std::string line;
        while (std::getline(in,line)) {
            if (!line.empty() && line.back()=='\r') line.pop_back();
            std::istringstream row(line);
            std::vector<std::string> fields;
            std::string f;
            while (std::getline(row,f,'\t')) fields.push_back(f);
            if (fields.size()==2 || fields.size()==6) init[fields.front()].push_back(fields.back());
        }
    }
    EngineHub hub;
    hub.init_default();
    int rows=0;
    for (const auto& p:load_puzzles_csv(csv)) {
        if (!id.empty() && id!=p.id) continue;
        if (!p.valid || !hub.supports(p) || !hub.ef.loaded) return 2;
        double start=now_sec();
        auto g=TargetGraph::build(p);
        std::atomic<bool> stop(false);
        SolveOutcome out;
        ef_construct::solve_ef_construct(p,g,hub,start+seconds,stop,0,seed,out,init[p.id],polish);
        std::cout<<"{\"puzzle_id\":"<<jstr(p.id)<<",\"folder\":"<<jstr(p.folder)
                 <<",\"length\":"<<p.n<<",\"elapsed_s\":"<<now_sec()-start
                 <<",\"evals\":"<<out.evals<<",\"stage\":"<<jstr(out.stage)
                 <<",\"solved\":"<<(out.solved?"true":"false")
                 <<",\"bp\":"<<(out.seq.empty()?-1:out.bp)<<",\"gap\":"<<out.gap
                 <<",\"sequence\":"<<jstr(out.seq)<<"}"<<std::endl;
        ++rows;
    }
    return rows ? 0 : 2;
}
