#pragma once
#include <cstdint>
// For an ungapped local alignment, the highest scoring subinterval
// either stays within one half or joins a suffix to a prefix. Tabulate
// these short sums at startup, in hundredths, for all 4- and 5-mers.
struct Motif {
    struct Half { int peak=0, end=0; };
    Half left[256], right[1024];
    int loss[11];
    static Half half(int word,int begin,int count,int step) {
        static constexpr int motif[]={A,A,G,G,A,G,G,T,G};
        static constexpr int reward[]={55,100,145,145,120,145,145,95,40};
        Half h;
        for(int j=0;j<count;j++){
            int k=begin+step*j;
            int x=(word>>(2*(step==1?j:count-1-j)))&3;
            int add=x==motif[k]?reward[k]:(x==G && motif[k]==A?-110:-260);
            h.end=max(0,h.end+add);
            h.peak=max(h.peak,h.end);
        }
        return h;
    }
    Motif() {
        for(int i=0;i<256;i++)left[i]=half(i,0,4,1);
        for(int i=0;i<1024;i++)right[i]=half(i,8,5,-1);
        for(int sh=-5;sh<=5;sh++){
            int d=abs(sh),excess=max(0,d-2);
            loss[sh+5]=290+75*max(0,sh-1)+22*d+25*excess*excess;
        }
    }
    double score(const string& s,int i) const {
        // The search window is [-18,-2). C always mismatches and can
        // pad both the end of a sequence and missing bases.
        uint64_t bits=C|(C<<2)|(C<<4);
        for(int p=i-3;p>=i-18;p--){
            int x=p>=0?s[p]:C;
            bits=(bits<<2)|(x==N?C:x);
        }
        int best=0;
        for(int k=0;k<11;k++,bits>>=2){
            auto l=left[bits&255], r=right[(bits>>8)&1023];
            best=max(best,max({l.peak,r.peak,l.end+r.end})-loss[k]);
        }
        return .01*best;
    }
};
const Motif motif_scan;

// Pool four-base words within a window so a signal can shift by a few
// bases. Estimate enrichment relative to all plausible initiation sites.
struct Upstream {
    using Counts = array<double,256>;
    Counts sites{},background{};
    template<class Op>
    static void visit(const string& s, int i, Op apply) {
        if(i<16)return;
        int h=0,n=0;
        for(int k=i-16;k<i-4;k++){
            int x=s[k];
            if(x==N){n=0;continue;}
            h=(4*h+x)&255;
            if(++n>=4)apply(h);
        }
    }
    void finalize() {
        double p=0,b=0;
        for(int x=0;x<256;x++) {p+=sites[x];b+=background[x];}
        for(int x=0;x<256;x++){
            double q=(background[x]+2)/(b+512);
            double prior=900.+1.5/q;
            sites[x]=log((sites[x]+prior*q)/((p+prior)*q));
        }
    }
    double score(const string& s,int i) const {
        double sum=0,peak=-5;
        visit(s,i,[&](int h){sum+=sites[h];peak=max(peak,sites[h]);});
        return peak<=-5 ? 0 : .5*(sum/9+peak);
    }
};

struct StartCounts {
    static constexpr int U=36,D=21,L=U+D;
    using Profile=array<array<double,4>,L>;
    Profile profile{};
    Upstream::Counts words{};
    double n=0,sd=0;
    void count(const string& s,const Call& g) {
        int i=g.i;
        sd+=g.sd;
        n++;
        Upstream::visit(s,i,[&](int h){words[h]++;});
        for(int k=max(0,U-i);k<L;k++){
            int x=s[i-U+k];
            if(x<4)profile[k][x]++;
        }
    }
};

StartCounts potential_sites(const vector<Contig>& genome, const vector<Frames>& v) {
    StartCounts background;
    for(size_t t=0;t<genome.size();t++)
        for(auto& frame:v[t])for(auto& g:frame)
            if(!g.cut5 && start(g.c))background.count(genome[t].s[g.d],g);
    return background;
}

// Contrast probable starts with the genome's pool of alternative sites.
// Both sets have known starts within candidate reading frames.
struct Starts {
    using Profile=StartCounts::Profile;
    static constexpr int U=StartCounts::U, L=StartCounts::L;
    Profile profile{};
    Upstream words;
    array<double,64> cod{};
    double motif=0;
    Starts(const Sample& sample,const vector<Contig>& genome,const vector<vector<Call>>& paths,
           const StartCounts& background) {
        StartCounts chosen;
        array<double,64> counts{};
        for(size_t t=0;t<genome.size();t++)
            for(auto& g:paths[t]) if(!g.cut5 && g.c<64){
                counts[g.c]++;
                chosen.count(genome[t].s[g.d],g);
            }
        words.sites=chosen.words;
        words.background=background.words;
        words.finalize();
        const auto& pos=chosen.profile;
        const auto& bg=background.profile;
        double total=chosen.n;
        double delta=chosen.sd-total*background.sd/(background.n+1.);
        motif=clamp((delta+45)/(total+40.)*.82,0.,1.15);
        for(int c=0;c<64;c++) {
            double w=c==ATG?.83:c==GTG?.093:c==TTG?.065:c==ATT?.006:.002;
            double prob=(counts[c]+275*w)/(total+275);
            cod[c]=log(prob/sample.freq[c])-4;
        }
        for(int k=0;k<L;k++){
            if(k>=U && k<U+3)continue;
            double p=0,b=0;
            for(int x=0;x<4;x++){p+=pos[k][x];b+=bg[k][x];}
            int offset=k-U;
            double w=offset<-16?.22:offset<-4?.37:offset<0?.58:offset<10?.60:.31;
            for(int x=0;x<4;x++){
                double baseline=(bg[k][x]+5)/(b+20);
                profile[k][x]=w*log((pos[k][x]+145*baseline)/((p+145)*baseline));
            }
        }
    }
    double context(const string& s,int i) const {
        double score=0;
        for(int k=max(0,U-i);k<L;k++){
            int x=s[i-U+k];
            if(x<4)score+=profile[k][x];
        }
        return score;
    }
};
