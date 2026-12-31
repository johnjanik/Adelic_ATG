// A proposal on every low-to-high pair. The histogram stores all changes of
// the two dyadic tests from the starting precision through the exact masks.
#define ORBIT_LIBRARY
#include "../orbit-sum/orbit.cpp"
#include <utility>

constexpr double ceiling_u=2.64;
constexpr int cutoff=512;
constexpr int bits=8;
long double C;

struct Proposal {
    U a,b,d,e;
    double z,lo,hi,mass;
    Proposal(U a,U b): a(a),b(b),z(double(a)/b),mass(0) {
        if(z<1.46 || z>=ceiling_u || gcd(a,b)!=1) return;
        d=U(z)/gcd(b,U(z));
        U l=L[int(z*z)];
        e=l/gcd(l,times(b,b));
        lo=max(0.,log(1.5/(double(C)*z*z)));
        hi=log(ceiling_u/z);
        if(hi>lo) mass=(hi-lo)*(hi+lo)/(2.*z*e*pow(double(a)*b*d,2));
    }
};
vector<Proposal> boxes;
vector<double> weights;
const double extra=0.25/(cutoff*cutoff);

Cell cell(U n){
    Cell r{};
    for(int i=0;n!=1;i++){
        assert(i<small);
        r.e[i]=val(n,primes[i]);
        r.used=i+1;
        for(int j=r.e[i];j>0;j--) n/=primes[i];
    }
    return r;
}
Cell smallCell[61];

void prepare(){
    initialize();
    for(int i=1;i<=60;i++) if(60%i==0) smallCell[i]=cell(i);
    double s=0;
    for(int a=2;a<=cutoff;a++) for(int b=1;b<a;b++){
        Proposal p(a,b);
        if(!p.mass) continue;
        s+=p.mass;
        boxes.push_back(p);
        weights.push_back(s);
    }
}

using EntryMap=unordered_map<Key,U,Hash>;
struct Run {
    Orbit orbit;
    U eligible=0,tails=0,active=0,seen=0;
    int last=bits;
    Key v,key;
    vector<pair<U,U>> order;
    EntryMap counts;

    // Each base-3 digit means low (0), middle (1), or high (2).
    // Code zero means the proposed pair does not cross both thresholds.
    Key mask(const Proposal& p,int n,bool& low,bool& high) {
        Key code;
        code.reserve(order.size());
        low=false;
        high=false;
        for(auto [a,b]:order){
            long double r=(long double)a/b;
            long double x=r/orbit.x.u, y=1/(r*r*orbit.z.u);
            if(n){
                x=ldexp(ceil(ldexp(x,n)),-n);
                y=ldexp(ceil(ldexp(y,n)),-n);
            }
            int label=(x*y<=C)+(1.5L*x*y<=C);
            if(a==b) low=label==0;
            if(a==p.a && b==p.b) high=label==2;
            code.push_back(label);
        }
        return code;
    }

    void trial(){
        double r=uniform()*(weights.back()+extra);
        Proposal p(1,1);
        if(r<weights.back()){
            p=boxes[lower_bound(weights.begin(),weights.end(),r)-weights.begin()];
        }else{
            ++tails;
            U a=1+U(cutoff/sqrt(uniform()));
            U b=1+U(a*uniform());
            p=Proposal(a,b);
            double accept=p.mass*4.*a*a*a*(a-1)*(a-1)/(2.*a-1);
            assert(accept<=1.);
            if(uniform()>=accept) return;
        }
        double h=sqrt(p.lo*p.lo+uniform()*(p.hi-p.lo)*(p.hi+p.lo));
        double j=h*uniform();
        assert(p.d<=2 && p.e<=60);
        double x2=uniform()/p.z;
        if(x2<=1./depth) return;
        orbit.x={&smallCell[p.d],p.z*exp(j)};
        orbit.z={&smallCell[p.e],exp(h-j)};
        orbit.y={&smallCell[p.d],1./x2};
        orbit.enumerate(v,p.b,p.a);
        if(!contains(v,1,1) || !contains(v,p.a,p.b)) return;
        ++eligible;
        if(v.size()<6) return;
        order.clear();
        for(size_t i=0;i<v.size();i+=2){
            assert(max(v[i],v[i+1])<(1ULL<<31));
            order.emplace_back(v[i],v[i+1]);
        }
        sort(order.begin(),order.end(),[](auto x,auto y){
            return x.first*y.second<x.second*y.first;
        });
        key.clear();
        key.push_back(order.size());
        for(auto [a,b]:order){
            key.push_back(a);
            key.push_back(b);
        }
        bool low,high;
        Key exact=mask(p,0,low,high);
        if(!high) return;
        bool fine=low;
        Key current=mask(p,bits,low,high);
        if(!low) return;
        seen+=fine;
        active+=high;
        bool kept=high;
        if(high) key.insert(key.end(),current.begin(),current.end());
        else key.insert(key.end(),order.size(),0);
        // A finer grid can activate the high endpoint before the lower
        // one leaves the low class. Retain the entire sequence of changes.
        for(int n=bits+1;current!=exact;n++){
            assert(n<=60);
            last=max(last,n);
            current=mask(p,n,low,high);
            if(low && high){
                kept=true;
                if(!equal(current.rbegin(),current.rend(),key.rbegin()))
                    key.insert(key.end(),current.begin(),current.end());
            }else if(any_of(key.end()-order.size(),key.end(),[](U x){return x!=0;})){
                key.insert(key.end(),order.size(),0);
            }
        }
        if(kept) ++counts[key];
    }
};

int main(int argc,char**argv){
    assert(argc==4);
    U N=stoull(argv[1]);
    rng.seed(stoull(argv[2]));
    C=stold(argv[3]);
    prepare();
    Run run;
    for(U j=0;j<N;j++) run.trial();
    cout<<setprecision(17)<<weights.back()+extra<<" "<<N<<" "<<run.eligible
        <<" "<<run.active<<" "<<run.seen<<" "<<run.last<<" "<<run.tails<<"\n";
    for(auto& [k,v]:run.counts){
        cout<<v;
        for(U t:k) cout<<" "<<t;
        cout<<"\n";
    }
}
