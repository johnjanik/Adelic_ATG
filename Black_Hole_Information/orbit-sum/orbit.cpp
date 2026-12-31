// Independent samples of complete position orbits under an ascending source law.
// Build with g++ -std=c++17 -O3 orbit.cpp -o orbit
// Run with ./orbit numerator denominator draws seed > histogram
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <unordered_map>
#include <vector>
using namespace std;
using U = uint64_t;
using Key = vector<U>;
constexpr int depth = 40;
constexpr int limit = depth*depth*depth;
constexpr int small = 12; // primes through 37
vector<int> primes;
U L[depth+1];
mt19937_64 rng;

double uniform() { return (double(rng() >> 12)+.5)*0x1p-52; }
int val(U a, U p) {
    assert(a);
    int n=0;
    while(a%p==0){ a/=p; ++n; }
    return n;
}
U times(U a,U b) {
    assert(b && a<=UINT64_MAX/b);
    return a*b;
}
void initialize() {
    L[0]=1;
    for(int i=1;i<=depth;++i) L[i]=lcm(L[i-1],U(i));
    for(int p=2;p<=limit;++p){
        bool ok=true;
        for(int q:primes){
            if(q*q>p) break;
            if(p%q==0){ok=false;break;}
        }
        if(ok) primes.push_back(p);
    }
    assert(primes[small]==41);
}

// floor(1/U) has law 1/(n(n+1)). Accept with probability (n+1)/(2n).
U zeta2() {
    for(;;){
        U n=U(1./uniform());
        if(uniform() < .5+.5/n) return n;
    }
}
void divisors(U n, Key& d) {
    d.clear();
    d.push_back(1);
    for(U p=2;p<=n/p;p+=(p==2?1:2)){
        if(n%p) continue;
        size_t end=d.size();
        U k=1;
        do {
            k*=p;
            n/=p;
            for(size_t j=0;j<end;++j) d.push_back(k*d[j]);
        } while(n%p==0);
    }
    if(n>1){
        size_t end=d.size();
        for(size_t j=0;j<end;++j) d.push_back(n*d[j]);
    }
}

struct Cell {
    double cumulative,lo,len;
    int used=0;
    array<int,small> e{};
};
struct Coordinate {
    const Cell *cell;
    double u;
};
struct Arm {
    vector<Cell> cells;
    double mass=0;
    bool state;
    Arm(U a,U b,bool state):state(state){
        // u=1/x, for the source and the target of a/b.
        assert(a<=depth*depth && b<=depth*depth);
        double r=double(a)/b,lo=max(r,1.),hi=depth*min(r,1.);
        assert(lo<hi);
        vector<double> edges{lo,hi};
        for(int j=1;j<depth;++j)
            for(double x:{double(j),r*j}) if(lo<x && x<hi) edges.push_back(x);
        sort(edges.begin(),edges.end());
        for(size_t j=1;j<edges.size();++j){
            double x=edges[j-1],y=edges[j],u=.5*(x+y);
            if(y-x<1e-12) continue;
            U k=L[int(u/r)],old=L[int(u)];
            U target=times(b,k/gcd(k,a));
            U m=times(old/gcd(old,target),target);
            double width=state?log(y/x):1./x-1./y;
            mass+=width/m;
            Cell t{mass,state?log(x):1./y,width};
            for(int h=0;h<small;++h){
                t.e[h]=val(m,primes[h]);
                if(t.e[h]) t.used=h+1;
                for(int e=0;e<t.e[h];++e) m/=primes[h];
            }
            assert(m==1);
            cells.push_back(t);
        }
    }
    Coordinate draw()const{
        double t=uniform()*mass;
        for(const Cell& cell:cells) if(t<=cell.cumulative){
            double z=cell.lo+uniform()*cell.len;
            return {&cell,state?exp(z):1./z};
        }
        abort();
    }
};
struct Digits {
    // Given the exact residual gcd and square root, the remaining pair
    // is primitive, and the third residual is squarefree.
    int a=0,b=0,c=0;
};
struct Orbit {
    vector<Digits> d;
    int used;
    U n,f;
    Coordinate x,y,z;
    Key A,B;
    Orbit():d(primes.size()) {}
    void extend(int end) {
        while(used<end){
            int p=primes[used];
            Digits q;
            double choice=uniform()*(p+1);
            if(choice<2){
                int e=1;
                while(uniform()*p<1) ++e;
                (choice<1?q.a:q.b)=e;
            }
            q.c=(uniform()*(p+1)<1);
            if(used<small){
                q.a+=x.cell->e[used];
                q.b+=y.cell->e[used];
                q.c+=z.cell->e[used];
            }
            d[used++]=q;
        }
    }
    bool member(U a,U b,double r) {
        int m1=int(x.u/r),m2=int(y.u/r),m3=int(z.u*r*r);
        if(min({m1,m2,m3})<1) return false;
        int top=max({m1,m2,m3});
        assert(top<=limit);
        for(int h=0;h<int(primes.size()) && primes[h]<=top;++h){
            int p=primes[h];
            extend(h+1);
            int e=val(a,p)-val(b,p);
            int t=val(n,p)+e;
            int w=2*(val(f,p)-e);
            for(int k=p,j=1;k<=top;k*=p,++j){
                if((k<=m1 && d[h].a+t<j) ||
                   (k<=m2 && d[h].b+t<j) ||
                   (k<=m3 && d[h].c+w<j)) return false;
                if(k>top/p) break;
            }
        }
        return true;
    }
    void draw(const Arm& first,const Arm& second,const Arm& third,Key& key){
        x=first.draw();y=second.draw();z=third.draw();
        enumerate(key);
    }
    // Given cells with residual Haar digits, include optional common
    // factors in the first two digits and a square factor in the third.
    void enumerate(Key& key,U common=1,U square=1){
        used=0;
        f=times(square,zeta2());n=times(common,zeta2());
        U aa=f,bb=n;
        extend(max({x.cell->used,y.cell->used,z.cell->used}));
        for(int i=0;i<used;++i){
            for(int j=d[i].c/2;j;--j) aa=times(aa,primes[i]);
            for(int j=min(d[i].a,d[i].b);j;--j) bb=times(bb,primes[i]);
        }
        divisors(aa,A);
        divisors(bb,B);
        key.clear();
        for(U b:B) for(U a:A){
            double r=double(a)/b;
            if(r>min(x.u,y.u) || z.u*r*r<1 || gcd(a,b)!=1) continue;
            if(!member(a,b,r)) continue;
            key.push_back(a);
            key.push_back(b);
        }
    }
};
struct Hash {
    size_t operator()(const Key& v)const{
        U h=0;
        for(U x:v) h=(h^x)*0x9e3779b97f4a7c15ULL;
        return h;
    }
};
struct Entry {
    U count=0;
    double c=0,s=0,cc=0,cs=0;
    void add(double theta) {
        ++count;
        double a=cos(theta),b=sin(theta);
        c+=a;s+=b;cc+=a*a;cs+=a*b;
    }
};
bool contains(const Key& v,U a,U b){
    for(size_t j=0;j<v.size();j+=2) if(v[j]==a && v[j+1]==b) return true;
    return false;
}
#ifndef ORBIT_LIBRARY
int main(int argc,char**argv) {
    assert(argc==5 || argc==6);
    bool fixed_cut=argc==6;
    long double reference=fixed_cut?stold(argv[5]):0;
    initialize();
    U a=stoull(argv[1]),b=stoull(argv[2]),N=stoull(argv[3]);
    assert(b>0 && a>=b && a<depth && gcd(a,b)==1);
    rng.seed(stoull(argv[4]));
    Arm first(a,b,true),second(a,b,false),third(b*b,a*a,true);
    Orbit orb;
    unordered_map<Key,Entry,Hash> data;
    Key v;
    for(U j=0;j<N;++j){
        orb.draw(first,second,third,v);
        assert(contains(v,1,1) && contains(v,a,b));
        if(fixed_cut){
            // Count positions below each cut. Without all three intervals
            // represented the slope is identically zero by stationarity.
            if(v.size()<6) continue;
            long double h=reference*orb.x.u*orb.z.u;
            U low=0,under_high=0;
            for(size_t i=0;i<v.size();i+=2) {
                long double level=h*v[i]/v[i+1];
                low+=(level<1);
                under_high+=(level<1.5L);
            }
            if(!low || low==under_high || 2*under_high==v.size()) continue;
            v.push_back(low);
            v.push_back(under_high);
            ++data[v].count;
        }
        else if(a==2 && b==1) data[v].add(-log(2.)*log(orb.y.u/orb.x.u));
        else if(v.size()>=6) ++data[v].count;
    }
    cout<<setprecision(17);
    for(const auto& [k,e]:data){
        cout<<e.count;
        if(!fixed_cut && a==2 && b==1) cout<<" "<<e.c<<" "<<e.s<<" "<<e.cc<<" "<<e.cs;
        for(auto t:k) cout<<" "<<t;
        cout<<"\n";
    }
}
#endif
