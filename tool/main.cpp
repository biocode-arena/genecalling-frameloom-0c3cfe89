#include "sequence.hpp"
#include "coding.hpp"
#include "signals.hpp"
#include "path.hpp"
#include "groups.hpp"

// Phase bias is already in g.score at enumeration time. At this stage
// there is no local coding model, so use length and plausible initiation.
void seed_frame(const Contig& ct, vector<Call>& frame, const Sample& sample) {
    double scale=clamp(sample.stop_rate()/.04,.50,1.);
    for(auto& g:frame) {
        g.sd=g.cut5 ? 0 : motif_scan.score(ct.s[g.d],g.i);
        if(rare(g.c) && !g.cut5) {
            g.score=-1e6;
            continue;
        }
        double initiation=g.cut5 ? 1.7 : g.sd+(g.c==ATG ? 1.4 : g.c==GTG ? -.9 : -1.4);
        g.score+=scale*g.len()/68.-4.2+initiation+(g.cut3 ? 1.4 : 0);
    }
}

void rescore_frame(const Contig& ct, vector<Call>& frame, const Sample& sample,
                   const Coding& coding, const Starts& starts) {
    coding.evaluate(ct,frame);
    // Move gradually towards length and motif evidence in small samples.
    double small=sample.viral;
    double reliability=coding.strength*(1.-.7*small);
    double stop_rate=sample.stop_rate();
    double scale=clamp(stop_rate/.04,.50,1.);
    double length_weight=clamp(.012+.014*(.5-starts.motif),.006,.02)*clamp(stop_rate/.05,.38,1.);
    double slope=(length_weight*(1-small)+.010*small*scale)*reliability+.014*scale*(1-reliability);

    for(auto& g:frame) {
        int len=g.len();
        auto& s=ct.s[g.d];
        double initiation=2.;
        if(!g.cut5) {
            initiation=starts.cod[g.c]+(.72+.28*small)*starts.motif*(g.sd-1.1)
                       +starts.context(s,g.i)+(1-small)*starts.words.score(s,g.i);
        }
        double penalty=0;
        if(!g.cut3 && !g.cut5)penalty=max(0.,(210.-len)*.01)+.08*max(0,125-len);
        if(!g.cut5 && rare(g.c))penalty+=.8;
        double evidence=(.48+.14*small)*reliability*g.score;
        g.score=evidence+len*slope+initiation-2.9*small-(1-small)*(5.05+penalty)+(g.cut3 ? 2:0);
    }
}

vector<Call> decode(const Frames& v) {
    vector<Call> keep;
    size_t n=0;
    for(auto& f:v)n+=f.size();
    keep.reserve(n/3);
    // Two favorable neighbor transitions cannot offset this deficit.
    for(auto& f:v)for(auto& g:f)if(g.score>-4.5)keep.push_back(g);
    sort(keep.begin(),keep.end(),[](const Call& a,const Call& b){
        return tie(a.r,a.l,a.d)<tie(b.r,b.l,b.d);
    });
    return select_path(keep);
}

vector<vector<Call>> infer(const vector<Contig>& genome,int threads) {
    int count=int(genome.size());
    size_t bases=0;
    for(auto& c:genome)bases+=c.size();
    threads=min({threads,8,1+int(bases/55000)});
    Sample sample(genome,threads);
    vector<Frames> v(count);
    vector<vector<Call>> paths(count);
    auto pass=[&](const Coding* coding,const Starts* starts) {
        jobs(count*6,threads,[&](int task,int){
            int t=task/6,f=task%6;
            auto& frame=v[t][f];
            if(coding)rescore_frame(genome[t],frame,sample,*coding,*starts);
            else {
                frame=candidates(genome[t],sample,f);
                seed_frame(genome[t],frame,sample);
            }
        });
        jobs(count,threads,[&](int t,int){paths[t]=decode(v[t]);});
    };
    pass(nullptr,nullptr);
    auto background=codon_log_prob(sample.bg,435.);
    auto sites=potential_sites(genome,v);
    // Close spacing between chance stops in AT-rich DNA makes the initial
    // path a stronger estimator of codon use, so one refinement can suffice.
    int rounds=sample.gc<.38 && sample.total>200000 ? 1 : sample.gc<.58 ? 2 : 3;
    for(int it=0;it<rounds;it++) {
        Coding coding(sample,genome,paths,background);
        Starts starts(sample,genome,paths,sites);
        pass(&coding,&starts);
    }
    for(int t=0;t<count;t++)nested(genome[t],sample,v[t],paths[t]);
    return paths;
}

vector<vector<Call>> predict(vector<Contig>& genome,int threads) {
    if(genome.size()<2)return infer(genome,threads);
    auto groups=composition_groups(genome);
    if(groups.size()==1)return infer(genome,threads);
    vector<vector<Call>> result(genome.size());
    for(const auto& ids:groups) {
        vector<Contig> batch;
        batch.reserve(ids.size());
        for(int index:ids)batch.push_back(move(genome[index]));
        auto paths=infer(batch,threads);
        for(size_t i=0;i<ids.size();i++) {
            genome[ids[i]]=move(batch[i]);
            result[ids[i]]=move(paths[i]);
        }
    }
    return result;
}

void run(const string& input,const string& output,int threads) {
    auto genome=read_fasta(input);
    auto paths=predict(genome,threads);
    ofstream out(output);
    out.exceptions(ios::badbit|ios::failbit);
    out<<"##gff-version 3\n";
    size_t serial=0;
    for(size_t t=0;t<genome.size();++t){
        auto& ct=genome[t];
        for(auto& g:paths[t]) {
            // Open 3' candidates participate in the path but lack a stop.
            if(g.cut3)continue;
            out<<ct.name<<"\tFrameLoom\tCDS\t"<<g.l+ct.offset+1<<'\t'<<g.r+ct.offset
               <<"\t.\t"<<(g.d?'-':'+')<<"\t0\tID=cds"<<++serial<<'\n';
        }
    }
    out.close();
}

int main(int argc,char** argv) {
    try{
        if(argc!=4)throw runtime_error("usage: run.sh genome.fna out.gff3 threads");
        run(argv[1],argv[2],max(1,stoi(argv[3])));
    } catch(const exception& e){
        cerr<<"FrameLoom: "<<e.what()<<'\n';
        return 1;
    }
}
