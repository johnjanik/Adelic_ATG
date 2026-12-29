// BHI-10. Charge expectations with a clean inverse. C++17.
// Adapted from BHI-09 cuts.cpp for the 182 three-weight inputs at N=8.
// Build with g++ -std=c++17 -O3. Requires libstdc++ bitset::_Find_first.
// Usage: ./cuts8 8 LAST [FIRST]. Search time grows rapidly with LAST.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using namespace std;

#include <bitset>
using Mask=bitset<192>;
constexpr int nmax=8, tmax=32;
int n,t,words;
long long count_routes,passed;
int path[tmax], left_seen[tmax], right_seen[tmax];
Mask initial_bits[nmax],target[nmax],all;
int x[192],y[192];
struct Classes {
    Mask cell[192];
    bool used=false;
    void init(int a,int b) {
        if(used)return;
        used=true;
        int p[512];iota(p,p+512,0);
        auto root=[&p](int i){
            while(i!=p[i]){p[i]=p[p[i]];i=p[i];}
            return i;
        };
        for(int i=0;i<words;i++)p[root(x[i]&a)]=root(256+(y[i]&b));
        int rep[512];
        fill(rep,rep+512,-1);
        for(int i=0;i<words;i++){
            int c=root(x[i]&a);
            if(rep[c]<0)rep[c]=i;
            cell[rep[c]].set(i);
        }
        for(int i=0;i<words;i++)cell[i]=cell[rep[root(x[i]&a)]];
    }
    Mask close(Mask m) const{
        Mask z{};
        for(auto j=m._Find_first();j<192;j=m._Find_first()){
            z|=cell[j];
            m&=~cell[j];
        }
        return z;
    }
} classes[256][256];
Classes* group(int a,int b){
    Classes *g=&classes[a][b];
    g->init(a,b);
    return g;
}
void init(){
    for(int u=0;u<(1<<n);u++){
        int b=__builtin_popcount(u)-n/2;
        if(abs(b)>1)continue;
        int j=words++;
        x[j]=u;y[j]=b?u:u^((1<<n)-1);
        all.set(j);
        for(int i=0;i<n;i++){
            if(x[j]>>i&1)initial_bits[i].set(j);
            if(y[j]>>i&1)target[i].set(j);
        }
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
        if(k<t)site[k].group=group(left_seen[j],right_seen[k]);
        if(j)carrier[j].group=group(left_seen[j-1],right_seen[j]);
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
                if((h|l).none())continue;
                if(((h&lo[i])|(l&hi[i])).any()) return false;
                Wire &w=*a[i];
                if(i>=2)swap(l,h);
                assert(w.group);
                w.lo|=w.group->close(l);
                w.hi|=w.group->close(h);
                if((w.lo&w.hi).any())return false;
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
            if(passed<=100){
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
// Prescribe the initial sweep and its reversal. Only the middle is free.
void middle(int j) {
    if(j==t-n){
        if(path[j-1]==path[j])return;
        ++count_routes;
        if(possible()){
            ++passed;
            for(int i=0;i<t;i++)cout<<path[i];
            cout<<'\n';
        }
        return;
    }
    for(int i=0;i<n;i++)if(i!=path[j-1]){
        path[j]=i;
        middle(j+1);
    }
}
int main(int argc,char **argv) {
    if(argc==2 && string(argv[1])=="sweeps"){
        n=8; init();
        for(t=20;t<=21;t++){
            count_routes=passed=0;
            for(int i=0;i<n;i++)path[i]=path[t-1-i]=i;
            middle(n);
            cerr<<"visits "<<t<<" schedule count "<<count_routes
                <<" to check "<<passed<<endl;
        }
        return 0;
    }
    if(argc<3)return 1;
    n=stoi(argv[1]); int last=stoi(argv[2]);
    if((n!=4&&n!=6&&n!=8)||last<2*n-1||last>19)return 1;
    if(argc>4 || (argc==4 && (stoi(argv[3])<2*n-1||stoi(argv[3])>last)))return 1;
    init();
    for(t=argc==4?stoi(argv[3]):2*n-1;t<=last;t++){
        count_routes=passed=0;
        enumerate_routes(0,0,0);
        cout<<"sites "<<n<<" visits "<<t<<" schedules "<<count_routes
            <<" unresolved "<<passed<<endl;
    }
}
