// BHI-09. Charge expectations with a clean inverse. C++17.
// A bit in a mask denotes one promised input. No SAT library is needed.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
using Mask = uint64_t;
constexpr int nmax=6, tmax=18;
int n, t, words, count_routes, passed;
int path[tmax], left_seen[tmax], right_seen[tmax];
Mask initial_bits[nmax], target[nmax], all;
struct Classes {
    Mask cell[64];
    Mask close(Mask m) const {
        Mask out=0;
        while(m){
            Mask group=cell[__builtin_ctzll(m)];
            out|=group;
            m &= ~group;
        }
        return out;
    }
} classes[64][64];
void init() {
    vector<int> x,y;
    for(int u=0;u<(1<<n);u++){
        int b=__builtin_popcount(u)-n/2;
        if(abs(b)>1) continue;
        x.push_back(u);
        y.push_back(b?u:u^((1<<n)-1));
    }
    words=x.size(); all=(Mask(1)<<words)-1;
    for(int j=0;j<words;j++) for(int i=0;i<n;i++){
        if(x[j]>>i&1)initial_bits[i]|=Mask(1)<<j;
        if(y[j]>>i&1)target[i]|=Mask(1)<<j;
    }
    // Join of two partitions. A wire is a function of either end.
    for(int a=0;a<1<<n;a++)for(int b=0;b<1<<n;b++){
        auto &g=classes[a][b];
        for(int i=0;i<words;i++){
            g.cell[i]=0;
            for(int j=0;j<words;j++)
                if(!((x[i]^x[j])&a)||!((y[i]^y[j])&b))
                    g.cell[i]|=Mask(1)<<j;
        }
        for(int i=0;i<words;i++)for(int j=0;j<words;j++)
            if(g.cell[j]>>i&1)g.cell[j]|=g.cell[i];
    }
}
struct Wire {
    Mask lo,hi; // definitely zero and definitely one
    const Classes* group;
};
struct Vertex {
    Wire *a[4];
};
bool possible() {
    int s=0;
    for(int j=0;j<t;j++) left_seen[j]=(s|=1<<path[j]);
    s=0;
    for(int j=t-1;j>=0;j--) right_seen[j]=(s|=1<<path[j]);
    Wire carrier[tmax+1]{}, site[tmax+nmax]{};
    Vertex v[tmax];
    int next[nmax];
    for(int i=0;i<n;i++){
        next[i]=t+i;
        site[t+i]={all^target[i],target[i],nullptr};
    }
    carrier[0]=carrier[t]={all,0,nullptr};
    for(int j=t-1;j>=0;j--){
        int i=path[j], k=next[i];
        v[j]={{&carrier[j],&site[j],&carrier[j+1],&site[k]}};
        if(k<t)site[k].group=&classes[left_seen[j]][right_seen[k]];
        if(j)carrier[j].group=&classes[left_seen[j-1]][right_seen[j]];
        next[i]=j;
    }
    for(int i=0;i<n;i++)site[next[i]]={all^initial_bits[i],initial_bits[i],nullptr};
    bool changed=true;
    for(int pass=0;changed;pass++){
        changed=false;
        for(int r=0;r<t;r++){
            int j=pass%2?t-1-r:r;
            const auto &a=v[j].a;
            // Two of (input, input, 1-output, 1-output) sum to one each
            // at an extreme. Their total is two even on quantum trajectories.
            Mask hi[4]={a[0]->hi,a[1]->hi,a[2]->lo,a[3]->lo};
            Mask lo[4]={a[0]->lo,a[1]->lo,a[2]->hi,a[3]->hi};
            for(int i=0;i<4;i++){
                int b=i^1,c=i^2,d=i^3;
                Mask h=((lo[b]&lo[c])|(lo[b]&lo[d])|(lo[c]&lo[d]))&~hi[i];
                Mask l=((hi[b]&hi[c])|(hi[b]&hi[d])|(hi[c]&hi[d]))&~lo[i];
                if(!(h|l))continue;
                if((h&lo[i])|(l&hi[i])) return false;
                Wire &w=*a[i];
                if(i>=2)swap(l,h);
                assert(w.group);
                w.lo|=w.group->close(l);
                w.hi|=w.group->close(h);
                if(w.lo&w.hi)return false;
                changed=true;
            }
        }
    }
    return true;
}
void enumerate_routes(int j,int seen,int tail){
    if((seen<n && t-j < n-seen+n-1)|| (seen==n && t-j < __builtin_popcount(tail)))return;
    if(j==t){
        int rev[nmax]={}, k=0;
        for(int r=0;r<t;r++){
            int &idx=rev[path[t-1-r]];
            if(!idx)idx=++k;
            if(idx-1<path[r])return;
            if(idx-1>path[r])break;
        }
        ++count_routes;
        if(possible()){
            ++passed;
            if(passed<=500){
                cout<<"survives ";
                for(int i=0;i<t;i++)cout<<path[i];
                cout<<endl;
            }
        }
        return;
    }
    for(int b=0;b<min(n,seen+1);b++)if(!j||b!=path[j-1]){
        path[j]=b;
        enumerate_routes(j+1,max(b+1,seen),seen==n?(tail&~(1<<b)):((1<<(n-1))-1));
    }
}
int main(int argc,char **argv) {
    if(argc!=3)return 1;
    n=stoi(argv[1]); int last=stoi(argv[2]);
    if((n!=4&&n!=6)||last<2*n-1||last>16)return 1;
    init();
    for(t=2*n-1;t<=last;t++){
        count_routes=passed=0;
        enumerate_routes(0,0,0);
        cout<<"sites "<<n<<" visits "<<t<<" schedules "<<count_routes
            <<" unresolved "<<passed<<endl;
    }
}
