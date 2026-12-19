#pragma once
// Build base conditionals from a codon-pair histogram. The first base
// uses up to 3 previous bases, the second 4 and the last 5. Shorter
// histories supply a prior when a word is rare.
Hex codon_log_prob(const Hex& counts,double prior) {
    Hex logp{};
    for(int shift:{4,2,0}){
        Hex first{},second{};
        first.fill(.25);
        double* prob=first.data();
        double* next=second.data();
        for(int k=0;k<=5-shift/2;k++){
            int n=4<<(2*k);
            Hex cnt{};
            for(int h=0;h<4096;h++)cnt[(h>>shift)&(n-1)]+=counts[h];
            double w=k==0?4.:prior*(k>=3?1.5:1.);
            for(int m=0;m<n;m+=4){
                double norm=cnt[m]+cnt[m+1]+cnt[m+2]+cnt[m+3]+w;
                for(int x=m;x<m+4;x++)
                    next[x]=(cnt[x]+prob[x&((n/4)-1)]*w)/norm;
            }
            swap(prob,next);
        }
        for(int h=0;h<4096;h++)logp[h]+=log(prob[h>>shift]);
    }
    return logp;
}
struct Coding {
    Hex weight{};
    double strength=0;
    Coding(const Sample& sample,const vector<Contig>& genome,
           const vector<vector<Call>>& paths,const Hex& background) {
        Hex in{};
        double total=0;
        for(size_t t=0;t<genome.size();++t){
            for(auto& g:paths[t]){
                auto& s=genome[t].s[g.d];
                if(g.len()<180 && sample.total>40000) continue;
                int begin=g.i+(g.cut5?0:12);
                int prev=64;
                for(int p=begin;p<g.j-3;p+=3){
                    int c=codon(s,p);
                    if(c!=64 && prev!=64){in[64*prev+c]++;total++;}
                    prev=c;
                }
            }
        }
        // Model the unoccupied part of the sequence separately. Since
        // there may be little of it, shrink strongly towards genomic odds.
        Hex gaps{};
        double windows=0;
        for(size_t t=0;sample.viral<1 && t<genome.size();t++){
            int cursor=0;
            auto count_gap=[&](int until){
                for(int d=0;d<2;d++){
                    auto& s=genome[t].s[d];
                    int a=d?int(s.size())-until:cursor;
                    int b=d?int(s.size())-cursor:until;
                    int h=0,n=0;
                    for(int j=a;j<b;j++){
                        if(s[j]>=4){n=0;continue;}
                        h=(h*4+s[j])&4095;
                        if(++n>=6){gaps[h]++;windows++;}
                    }
                }
            };
            for(auto& g:paths[t]){count_gap(g.l);cursor=g.r;}
            count_gap(genome[t].size());
        }
        Hex gap{};
        if(windows>0)gap=codon_log_prob(gaps,120.);
        double mix=.28*(1.-sample.viral)*windows/(windows+8000.);
        auto a=codon_log_prob(in,120.);
        auto& b=background;
        strength=total/(total+3000.);
        for(int h=0;h<4096;h++)
            weight[h]=clamp(a[h]-b[h]+mix*clamp(b[h]-gap[h],-1.,1.),-3.,3.);
    }
    // Each frame is stored from right to left in translation order.
    // All starts with the same stop share a suffix. Extend its sum once.
    void evaluate(const Contig& ct,vector<Call>& v) const {
        int last=-1,d=-1,cursor=0,right=64;
        double coding=0;
        for(auto& g:v) {
            auto& s=ct.s[g.d];
            if(g.j!=last || g.d!=d) {
                last=g.j; d=g.d;cursor=g.j-(g.cut3?0:3);right=64;coding=0;
            }
            while(cursor>g.i+3){
                cursor-=3;
                int c=codon(s,cursor);
                if(c<64 && right<64) coding+=weight[c*64+right];
                right=c;
            }
            g.score=coding;
        }
    }
};
