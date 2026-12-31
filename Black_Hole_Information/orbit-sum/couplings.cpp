// Numerical trace coefficients for the sampled matrices. Inputs are integer
// ratios. The two real reciprocal coordinates are both restricted below 40.
#include <cassert>
#include <cstdint>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <map>
using namespace std;
using U=uint64_t;
using Wide=unsigned __int128;
constexpr int D=40;
static U L[D+1];
static map<pair<U,U>,double> cache;

// Source reciprocal u from a/b through 40. The target has u'=ub/a.
static long double arm(U a,U b){
    long double r=(long double)a/b;
    if(r>=D) return 0;
    long double sum=0;
    for(int i=int(r);i<D;++i){
        long double x=max(r,(long double)i);
        int j=max(1,int(x/r));
        for(;j<D && j*r<i+1;++j){
            long double lo=max(x,j*r),hi=min(i+1.L,(j+1)*r);
            if(hi<=lo) continue;
            Wide m=Wide(b)*(L[j]/gcd(a,L[j]));
            U factor=L[i]/gcd(L[i],U(m%L[i]));
            sum+=(1/lo-1/hi)/factor/(long double)m;
        }
    }
    return sum;
}
extern "C" void fill(int n,int count,const U* pairs,double* matrix,double volume){
    if(!L[1]){
        L[0]=1;
        for(int j=1;j<=D;++j) L[j]=lcm(L[j-1],U(j));
    }
    for(int h=0;h<count;++h){
        for(int i=1;i<n;++i)for(int j=0;j<i;++j){
            U a=pairs[2*i]*pairs[2*j+1], b=pairs[2*i+1]*pairs[2*j];
            assert(a>b && b>0);
            U d=gcd(a,b);
            a/=d;b/=d;
            assert(a<=UINT32_MAX);
            auto [t,created]=cache.try_emplace({a,b},0.);
            if(created){
                long double s=arm(a,b)/volume;
                t->second=s*s*arm(a*a,b*b)/volume;
            }
            matrix[n*i+j]=matrix[n*j+i]=t->second;
        }
        pairs+=2*n;
        matrix+=n*n;
    }
}
