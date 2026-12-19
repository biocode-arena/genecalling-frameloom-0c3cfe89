#pragma once

// Most collections can share statistics. For heterogeneous assemblies,
// split on contig GC only when both sides have substantial sequence and
// the difference accounts for appreciable length-weighted variation.
struct Composition {
    int index;
    double length, gc;
};
using Groups=vector<vector<int>>;

void split_gc(const vector<Composition>& sorted, int lo, int hi, int depth, Groups& out) {
    double total=0, gc=0;
    for(int i=lo;i<hi;i++) {
        total+=sorted[i].length;
        gc+=sorted[i].gc;
    }
    double left=0, part=0, best=0;
    int cut=lo;
    for(int i=lo;i+1<hi && depth<3;i++) {
        left+=sorted[i].length;
        part+=sorted[i].gc;
        double right=total-left;
        if(min(left,right)<60000)continue;
        double delta=(gc-part)/right-part/left;
        double variance=(left/total)*(right/total)*delta*delta;
        if(delta>=.10 && variance>.0016 && variance>best) {
            best=variance;
            cut=i+1;
        }
    }
    if(cut!=lo) {
        split_gc(sorted,lo,cut,depth+1,out);
        split_gc(sorted,cut,hi,depth+1,out);
    } else {
        auto& ids=out.emplace_back();
        for(int i=lo;i<hi;i++)ids.push_back(sorted[i].index);
        sort(ids.begin(),ids.end());
    }
}

Groups composition_groups(const vector<Contig>& genome) {
    int count=int(genome.size());
    vector<Composition> order;
    order.reserve(count);
    for(int t=0;t<count;t++){
        int n=0,gc=0;
        for(int x:genome[t].s[0]) {
            n+=x<N;
            gc+=x==C || x==G;
        }
        // Shrink the noisiest estimates towards the middle.
        order.push_back({t,double(n),double(gc)});
    }
    sort(order.begin(),order.end(),[](const Composition& a,const Composition& b) {
        double x=(a.gc+40)/(a.length+80),y=(b.gc+40)/(b.length+80);
        return tie(x,a.index)<tie(y,b.index);
    });
    Groups result;
    split_gc(order,0,count,0,result);
    return result;
}
