#pragma once
// FrameLoom - protein coding intervals on unaligned DNA
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <climits>
#include <exception>
#include <mutex>
#include <fstream>
#include <iostream>
#include <atomic>
#include <thread>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
using namespace std;

constexpr int A=0,C=1,G=2,T=3,N=4;
constexpr int ATG=14,GTG=46,TTG=62,CTG=30,ATT=15,ATA=12,ATC=13,TAA=48,TAG=50,TGA=56;
int base(char c) {
    switch (toupper((unsigned char)c)) {
        case 'A':return A;
        case 'C':return C;
        case 'G':return G;
        case 'T':case 'U':return T;
        default:return N;
    }
}
template<class Function>
void jobs(int n,int threads,const Function& fn) {
    if(threads==1 || n<2) {
        for(int j=0;j<n;j++) fn(j,0);
        return;
    }
    atomic<int> index{0};
    exception_ptr error;
    mutex guard;
    auto worker=[&](int id){
        try {
          while(true) {
            int j=index.fetch_add(1,memory_order_relaxed);
            if(j>=n)break;
            fn(j,id);
          }
        } catch(...) {
            lock_guard<mutex> lock(guard);
            if(!error)error=current_exception();
        }
    };
    vector<thread> pool;
    pool.reserve(min(n,threads)-1);
    // If a worker cannot be started, its tasks stay in the shared queue.
    for(int i=1;i<min(n,threads);i++) {
        try {pool.emplace_back(worker,i);}
        catch(const system_error&) {break;}
    }
    worker(0);
    for(auto& th:pool)th.join();
    if(error)rethrow_exception(error);
}

struct Contig {
    string name,s[2];
    int offset=0;
    int size() const { return int(s[0].size()); }
};
vector<Contig> read_fasta(const string& path) {
    ifstream in(path);
    if(!in) throw runtime_error("cannot read FASTA");
    string line;
    vector<Contig> v;
    array<char,256> lut;
    for(int ch=0;ch<256;ch++)lut[ch]=char(base(char(ch)));
    string name,seq;
    // Keep original coordinates when a stretch of ambiguity separates
    // assembled sequence. The two flanks have independent open frames.
    const string missing(9,char(N));
    auto finish=[&](){
        if(seq.size()>INT_MAX-256)throw runtime_error("contig exceeds coordinate range");
        size_t from=0;
        while(from<seq.size()){
            size_t to=seq.find(missing,from);
            if(from!=to){
                v.emplace_back();
                auto& ct=v.back();
                ct.name=name;
                ct.offset=int(from);
                if(from==0 && to==string::npos)ct.s[0]=move(seq);
                else ct.s[0]=seq.substr(from,to-from);
            }
            if(to==string::npos)break;
            from=seq.find_first_not_of(char(N),to);
        }
        seq.clear();
    };
    while(getline(in,line)) {
        if(line.empty())continue;
        if(line.front()=='>'){
            finish();
            name.clear();
            istringstream(line.substr(1)) >> name;
            if(name.empty())throw runtime_error("missing sequence ID");
        } else if(!name.empty()) {
            for(unsigned char ch:line) if(ch>32)seq+=lut[ch];
        }
    }
    if(in.bad())throw runtime_error("FASTA input error");
    finish();
    if(v.size()>INT_MAX/6)throw runtime_error("too many sequence segments");
    for(auto& ct:v) {
        auto& rev=ct.s[1]; rev.resize(ct.size());
        for(int i=ct.size()-1;i>=0;--i) {
            int x=ct.s[0][i]; rev[ct.size()-1-i]=char(x==N?N:3-x);
        }
    }
    return v;
}
inline int codon(const string& s,int i) {
    int a=s[i],b=s[i+1],c=s[i+2];
    return ((a|b|c)&4)?64:(16*a+4*b+c);
}
inline bool stop(int c,int alt) {
    return c==TAA || ((c==TAG || c==TGA) && c!=alt);
}
inline bool start(int c) { return c==ATG || c==TTG || c==GTG; }

inline bool rare(int c) {return c==ATT || c==ATC || c==ATA || c==CTG;}
using Hex = array<double,4096>;
// Internally, all intervals are half open. i,j run with the translation
// direction, l,r run with the FASTA sequence.
struct Call {
    int l,r,d,i,j,c;
    bool cut5,cut3;
    double score=0, sd=0;
    int len() const {return r-l;}
};
using Frames=array<vector<Call>,6>;

struct Counts {
    Hex bg{};
    double gc_count=0,bases=0,words=0,mass[3]={};
    void add(const string& s) {
        int codes[]={-1,TGA,TAG};
        int a[3][3]={};
        int h=0,nrun=0;
        for(int i=0;i<(int)s.size();i++){
            int x=s[i];
            if(x==N){nrun=0; continue;}
            gc_count+=x==G || x==C; bases++;
            h=((h<<2)+x)&4095;
            if(++nrun>=6) {bg[h]++;words++;}
            int c=h&63;
            if(nrun>=3 && stop(c,-1)){
                int f=i%3;
                for(int k=0;k<3;k++) if(c!=codes[k]){
                    mass[k]+=max(0,i+1-a[f][k]-750);
                    a[f][k]=i+1;
                }
            }
        }
    }
};
struct Sample {
    int alt=-1;
    double gc=.5,total=0;
    Hex bg{};
    array<double,64> freq{};
    double viral=0;
    double stop_rate() const {
        return freq[TAA]+(alt==TGA ? 0 : freq[TGA])+(alt==TAG ? 0 : freq[TAG]);
    }
    Sample(const vector<Contig>& genome,int threads) {
        double mass[3]={}, gc_count=0, bases=0, words=0;
        int codes[]={-1,TGA,TAG};
        for(auto& ct:genome) {
            total+=ct.size();
        }
        vector<Counts> tally(threads);
        jobs(2*int(genome.size()),threads,[&](int task,int id){
            tally[id].add(genome[task/2].s[task%2]);
        });
        for(auto& t:tally){
            gc_count+=t.gc_count; bases+=t.bases; words+=t.words;
            for(int k=0;k<3;k++)mass[k]+=t.mass[k];
            for(int h=0;h<4096;h++)bg[h]+=t.bg[h];
        }
        gc=(gc_count+1)/(bases+2);
        for(int h=0;h<4096;h++) freq[h&63]+=bg[h];
        for(auto& x:freq) x=(x+1)/(words+64);
        viral=clamp((240000.-total)/150000.,0.,1.);
        // A reassignment must add substantial stop-free sequence beyond
        // 750 bases and clearly beat the other candidate reassignment.
        int k=mass[1]>mass[2]?1:2;
        if(mass[k]>1.65*mass[0]+3000 && mass[k]>1.24*mass[3-k] && mass[0]<.35*total)alt=codes[k];
    }
};
// Enumerate once, with starts in each reading frame ordered back from the stop.
vector<Call> candidates(const Contig& ct,const Sample& sample,int frame) {
    vector<Call> v;
    int n=ct.size(),d=frame/3,f=frame%3;
    if(n>1000)v.reserve(n/48);
    auto& s=ct.s[d];
    int e=n-f,amb=0;
    double bias=0;
    double rich=clamp((sample.gc-.46)/.2,0.,1.);
    int alt=sample.alt;
    auto gc=[](int x){return int(x==C || x==G);};
    bool open=true;
    for(int p=e-3;p>=0;p-=3){
        int c=codon(s,p);
        if(stop(c,alt)) { e=p+3;open=false;amb=0;bias=0;continue; }
        if(c==64) { if(++amb>=3){e=p+3;open=true;bias=0;} }
        else amb=0;
        // In GC-rich sequences, long ORFs alone can be weak seeds.
        // Favor G at position one and GC at the wobble position in the
        // initial path only. Subsequent passes use observed word counts.
        if(rich>0 && c<64) {
            int x=s[p];
            bias+=gc(s[p+2])-.3*gc(x)-.7*gc(s[p+1])+.65*((x==G)-(x==C));
        }
        bool edge=p<3;
        if(e-p < (edge || open?42:75)) continue;
        if(!start(c) && !edge && !rare(c))continue;
        v.push_back({d?n-e:p,d?n-p:e,d,p,e,c,edge,open,.076*rich*bias});
    }
    return v;
}
