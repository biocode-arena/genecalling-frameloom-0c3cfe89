#pragma once
double spacing(const Call& a,const Call& b) {
    int gap=b.l-a.r;
    if(a.l>=b.l || a.r>=b.r || gap < -(min({165,a.len(),b.len()})*2/3)) return -1e20;
    if(a.d!=b.d) {
        if(a.d==1)return min(0.,(gap-40)*.055);
        return gap>=0?0.:gap*.09;
    }
    if(gap==-4) return 2.45;
    if(gap==-1) return 1.85;
    if(gap>=0) return max(0.,.95-.013*gap);
    return .65+gap*.055;
}
// Weighted interval path, ordered by increasing right endpoint. Only
// nearby predecessors need an explicit transition. For earlier endpoints
// pref is the best predecessor, including its full history.
vector<Call> select_path(const vector<Call>& v){
    if(v.size()>INT_MAX) throw runtime_error("too many candidates");
    int n=int(v.size()), top=-1;
    vector<int> prev(n,-1),pref(n,-1);
    vector<double> score(n);
    for(int b=0;b<n;b++){
        double best=0;
        int k=b-1;
        int bound=v[b].l+min(165,v[b].len())*2/3;
        if(k>=0 && v[k].r>bound){
            k=int(upper_bound(v.begin(),v.begin()+b,bound,
                [](int r,const Call& c){return r<c.r;})-v.begin())-1;
        }
        for(;k>=0;k--){
            bool far=v[k].r+75<v[b].l;
            int a=far?pref[k]:k;
            if(a<0)break;
            double value=score[a]+(far?0:.8*spacing(v[a],v[b]));
            if(value>best){best=value; prev[b]=a;}
            if(far)break;
        }
        score[b]=best+v[b].score;
        if(score[b]>(top<0?0:score[top]))top=b;
        pref[b]=top;
    }
    vector<Call> path;
    for(int i=top;i>=0;i=prev[i]) path.push_back(v[i]);
    reverse(path.begin(),path.end());
    return path;
}

// In compact, strongly co-oriented sequences there can be genes encoded
// within a larger gene. In the second frame both the composition and the
// bulk of the interval have already been explained by the primary path.
void nested(const Contig& ct,const Sample& sample,const Frames& v,vector<Call>& path) {
    if(sample.viral<.5 || path.size()<3)return;
    double span[2]={};
    for(auto& g:path)span[g.d]+=g.len();
    double rate=clamp(sample.stop_rate()/3.,.007,.023);
    vector<tuple<double,int,int>> add;
    for(int f=0;f<6;f++)for(int h=0;h<(int)v[f].size();h++){
        auto& g=v[f][h];
        if(g.cut3 || g.cut5 || g.len()<105 || !start(g.c) || g.sd<1.1) continue;
        if(span[g.d]<3*span[1-g.d])continue;
        auto& s=ct.s[g.d];
        double val=min(4.5,rate*g.len())+g.sd-(g.c==ATG?0:g.c==GTG?.95:1.8);
        if(val<3.)continue;
        // Evidence for coupling through an overlapping start and stop.
        bool coupled=false,near=false,overlap=false,blocked=false;
        for(auto& a:path) if(a.d==g.d){
            if(a.j==g.j || abs(a.i-g.i)<9) {blocked=true; break;}
            if(g.i==a.j-4 || g.i==a.j-1)coupled=true;
            if(a.i-g.j>=-4 && a.i-g.j<=15)near=true;
            if(min(a.j,g.j)-max(a.i,g.i)>=40)overlap=true;
        }
        if(blocked || !overlap)continue;
        if(g.i>=30 && stop(codon(s,g.i-2),sample.alt)) {
            bool open=true;
            for(int k=g.i-5;k>=0;k-=3) if(stop(codon(s,k),sample.alt)){open=false;break;}
            coupled|=open;
        }
        val+=(coupled?2.25:0)+(near?.75:0);
        // Require stronger initiation evidence for a start far into an ORF.
        int back=0;
        for(int k=g.i-3;k>=0 && back<270;k-=3) {
            if(stop(codon(s,k),sample.alt))break;
            back+=3;
        }
        val-=max(0,back-90)*.013;
        if(val>5.6) add.emplace_back(-val,f,h);
    }
    sort(add.begin(),add.end());
    for(auto [priority,f,h]:add) {
        auto& g=v[f][h];
        bool duplicate=false;
        for(auto& a:path) if(a.d==g.d && (a.j==g.j || abs(a.i-g.i)<9))duplicate=true;
        if(!duplicate)path.push_back(g);
    }
    sort(path.begin(),path.end(),[](const Call& a,const Call& b){
        return tie(a.l,a.r,a.d)<tie(b.l,b.r,b.d);
    });
}
