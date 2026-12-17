// Independent verification of circulant weighing matrix projections.
// Luis Barbier (FRONTIER).
// Standard input contains triples n k w. Output is one JSON record per line.
// No claimed counts or verdicts enter the search. Use --plain to disable the
// unit-group and residue reductions and visit every signed budget assignment.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>

using namespace std;
using Count = uint64_t;
using Row = vector<int>;

struct Node {
    Count total=0;
    int start=0,end=0,jump=0;
};
struct Arc { int orbit, coefficient, target; };

struct Audit {
    int n,k,w,s,t,scale=1,m,amplitude,root,first_mod=0;
    static constexpr Count max_leaves=999999999999999ULL;
    bool quotient;
    int translates;
    vector<Node> nodes;
    vector<Arc> arcs;
    vector<Row> orbits,forms,solutions;
    set<Row> distinct;
    Row units,unit_class;
    vector<Row> legal;
    Row group,index,moment,lags,front,values;
    vector<Count> passed;
    Count visited=0,centered=0,matched=0,capacity_fail=0,min_fail=0,max_fail=0;
    Count lift=0,proper=0;
    Row lift_gcd;
    string verdict;

    Audit(int n,int k,int w,bool shortened) : n(n),k(k),w(w),quotient(shortened) {
        assert(1<w && w<=n && n<=2000 && n%w==0 && 0<k && k<=n);
        for(s=1;s*s<k;s++){}
        assert(s*s==k && gcd(s,w)==1);
    }

    void normalize() {
        for(int i=1;i<w;i++) if(gcd(i,w)==1) group.push_back(i);
        int rem=s;
        for(int p=2;p<=rem;p++) if(rem%p==0) {
            Row power(w,0);
            for(int i=1;!power[i];i=i*p%w) power[i]=1;
            int pp=1;
            do { rem/=p; pp*=p; } while(rem%p==0);
            if(power[w-1]) scale*=pp;
            else group.erase(remove_if(group.begin(),group.end(),[&](int i){
                return !power[i];
            }),group.end());
        }
        t=s/scale;
        amplitude=n/(w*scale);
        assert(!group.empty() && group[0]==1);
        Row marked(w);
        for(int x=0;x<w;x++) if(!marked[x]) {
            Row orbit;
            for(int u:group) if(!marked[x*u%w]) {
                orbit.push_back(x*u%w);
                marked[x*u%w]=1;
            }
            sort(orbit.begin(),orbit.end());
            orbits.push_back(move(orbit));
        }
        // The units act transitively on residues with a fixed gcd with w.
        // Place the longest such classes first to make anchoring useful.
        Row widths(w+1);
        for(const auto &cell:orbits) widths[gcd(cell.front(),w)]++;
        sort(orbits.begin(),orbits.end(),[&](const auto& a,const auto& b){
            int i=gcd(a.front(),w),j=gcd(b.front(),w);
            if(widths[i]!=widths[j]) return widths[i]>widths[j];
            if(i!=j) return i<j;
            return a<b;
        });
        translates=w;
        for(int h:group) translates=gcd(translates,h-1);
        m=int(orbits.size()); index.assign(w,-1);
        for(int j=0;j<m;j++) {
            unit_class.push_back(gcd(w,orbits[j].front()));
            if(unit_class.back()==1) units.push_back(orbits[j].front());
            moment.push_back(accumulate(orbits[j].begin(),orbits[j].end(),0)%w);
            for(int x:orbits[j]) {assert(index[x]<0); index[x]=j;}
        }
        for(int x=0;x<w;x++) assert(index[x]>=0);
        front.resize(m); values.resize(m);
        assert(!units.empty() && units.front()==1);
        residue_filter();
    }

    // Test a necessary residue condition at all shorter projection orders.
    // This does not affect the unfiltered budget count.
    void residue_filter() {
        legal.assign(m,Row(amplitude+1,1));
        if(!quotient) return;
        for(int d=2;d<w;d++) if(w%d==0) {
            int scale_d=1;
            int remaining=t;
            for(int p=2;p<=remaining;p++) if(remaining%p==0) {
                int factor=1;
                do {remaining/=p;factor*=p;} while(remaining%p==0);
                int u=p%d;
                while(u!=1 && u!=d-1) u=u*p%d;
                if(u==d-1) scale_d*=factor;
            }
            for(int i=0;i<m;i++) {
                int residue=orbits[i][0]%d;
                Row coeff(m);
                for(int j=residue;j<w;j+=d) coeff[index[j]]++;
                int weight=int(orbits[i].size())/coeff[i];
                assert(weight*coeff[i]==int(orbits[i].size()));
                int mod=0;
                for(int j=0;j<m;j++) if(i!=j)mod=gcd(mod,coeff[j]);
                int bound=0;
                while(weight*(bound+scale_d)*(bound+scale_d)<=t*t)bound+=scale_d;
                for(int a=1;a<=amplitude;a++) if(legal[i][a]){
                    bool hit=false;
                    for(int z=-bound;z<=bound;z+=scale_d){
                        int residue_diff=z-coeff[i]*a;
                        if(mod ? residue_diff%mod==0:residue_diff==0){hit=true;break;}
                    }
                    legal[i][a]=hit;
                }
            }
        }
    }

    // Budgets P=sum m*a(a+1)/2 and N=sum m*a(a-1)/2 are nonnegative.
    // The target pair is equivalent to sum entries=t and norm squared=t*t.
    void transitions() {
        int P=t*(t+1)/2, N=t*(t-1)/2;
        int stride=(P+1)*(N+1);
        assert(Count(stride)*(m+1)<30000000ULL);
        nodes.resize((m+1)*stride);
        nodes[m*stride].total=1;
        nodes[m*stride].jump=m*stride;
        for(int i=m-1;i>=0;i--) {
            int z=orbits[i].size();
            int lim=0;
            while(lim<amplitude && z*(lim+1)*(lim+1)<=t*t) lim++;
            for(int p=0;p<=P;p++) for(int q=0;q<=N;q++) {
                int id=i*stride+p*(N+1)+q;
                Node &node=nodes[id];
                node.start=int(arcs.size()); node.jump=id;
                for(int a=-lim;a<=lim;a++) {
                    int r=p-z*a*(a+1)/2, l=q-z*a*(a-1)/2;
                    if(r<0 || l<0) continue;
                    auto &rest=nodes[(i+1)*stride+r*(N+1)+l];
                    if(!rest.total) continue;
                    assert(rest.jump>id);
                    arcs.push_back({i,a,rest.jump});
                    node.total=min(max_leaves+1,node.total+rest.total);
                }
                node.end=int(arcs.size());
                if(node.end==node.start+1 && !arcs.back().coefficient)
                    node.jump=arcs.back().target;
            }
        }
        root=P*(N+1)+N;
        assert(nodes[root].total==nodes[nodes[root].jump].total);
    }

    // Q is represented as diag(i)*a_i^2 + sum_{i>j} pair(i,j)*a_i*a_j.
    void equations() {
        // A shorter necessary equation can come from an intermediate cyclic projection.
        for(int d=2;d<w;d++) if(w%d==0 &&
             (!first_mod || abs(d-w/d)<abs(first_mod-w/first_mod))) first_mod=d;
        if(first_mod) {
            Row q(m*m);
            for(int x=0;x<w;x++) for(int y=x+first_mod;y<w;y+=first_mod){
                int i=index[x],j=index[y];
                q[max(i,j)*m+min(i,j)]+=2;
            }
            forms.push_back(move(q)); lags.push_back(-first_mod);
        }
        Row used(w);
        for(int d=1;d<w;d++) if(!used[d]) {
            for(int u:group) used[d*u%w]=used[w-(d*u%w)]=1;
            Row q(m*m);
            for(int x=0;x<w;x++){
                int i=index[x],j=index[(x+d)%w];
                q[max(i,j)*m+min(i,j)]++;
            }
            forms.push_back(move(q)); lags.push_back(d);
        }
        passed.resize(forms.size());
        assert(!forms.empty());
    }

    bool check_later(int depth) {
        passed[0]++;
        for(size_t h=1;h<forms.size();h++) {
            int val=0;
            for(int i=0;i<depth;i++) {
                const int *row=forms[h].data()+front[i]*m;
                int u=0;
                for(int j=0;j<=i;j++) u+=row[front[j]]*values[j];
                val+=u*values[i];
            }
            if(val) return false;
            passed[h]++;
        }
        return true;
    }

    void direct(const Row &x) const {
        int len=x.size();
        assert(accumulate(x.begin(),x.end(),0)==s);
        for(int d=0;d<len;d++) {
            int dot=0;
            for(int i=0;i<len;i++) dot+=x[i]*x[(i+d)%len];
            assert(dot==(d ? 0:k));
        }
    }

    static int rank_value(int c) { return 2*abs(c)+(c>0); }

    void enumerate(int node,int depth,int mu,int val) {
        const auto &v=nodes[node];
        if(v.start==v.end) {
            assert(v.total==1);
            visited++;
            if(mu%w) return;
            centered++;
            if(val || !check_later(depth)) return;
            Row x(w);
            for(int j=0;j<depth;j++) for(int a:orbits[front[j]]) x[a]=scale*values[j];
            if(distinct.count(x)) return;
            if(quotient) {
                // One representative of every unit coset modulo the fixed group
                // suffices to restore all translates by multiplication.
                for(int u:units) {
                    Row y(w);
                    for(int i=0;i<w;i++) y[i]=x[(i*u)%w];
                    distinct.insert(move(y));
                }
            } else distinct.insert(move(x));
            return;
        }
        for(int a=v.start;a<v.end;a++){
            const Arc &z=arcs[a];
            int i=z.orbit,c=z.coefficient;
            if(!c) {enumerate(z.target,depth,mu,val);continue;}
            if(quotient) {
                if(!legal[i][abs(c)]) continue;
                // In the first nonempty gcd class, move a largest ranked value
                // to its first orbit. A unit accomplishing this always exists.
                if(!depth && i && unit_class[i]==unit_class[i-1]) continue;
                if(depth && unit_class[i]==unit_class[front[0]] &&
                   rank_value(c)>rank_value(values[0])) continue;
            }
            if(depth) assert(front[depth-1]<i);
            front[depth]=i;values[depth]=c;
            const int *q=forms[0].data()+i*m;
            int tot=c*q[i];
            for(int j=0;j<depth;j++) tot+=q[front[j]]*values[j];
            enumerate(z.target,depth+1,mu+c*moment[i],val+c*tot);
        }
    }

    // At full order every surviving sequence is already ternary.
    void direct_rows() {
        assert(n==w);
        for(const auto &row:solutions) {
            int ref=-1,d=n;
            for(int i=0;i<n;i++) if(row[i]) {
                if(ref<0) ref=i;
                d=gcd(d,i-ref);
            }
            if(d==1) proper++;
            if(find(lift_gcd.begin(),lift_gcd.end(),d)==lift_gcd.end()) lift_gcd.push_back(d);
            lift++;
        }
        verdict=proper ? "proper":"improper-only";
    }

    // Try all ordered pairs, including equal rows, and all relative origins.
    // Sign changes correspond to a global negation and/or exchange of layers.
    void parity() {
        if(w%2==0 || (n/w)%2) {verdict="inconclusive";return;}
        const int half=n/(2*w);
        for(auto &a:solutions) for(auto &b:solutions) for(int r=0;r<w;r++) {
            int i=0;
            for(;i<w;i++) if((a[i]-b[(i+r)%w])%2) break;
            if(i<w) continue;
            matched++;
            int low=0,high=0;
            for(i=0;i<w;i++) {
                int u=(a[i]+b[(i+r)%w])/2,v=(a[i]-b[(i+r)%w])/2;
                if(abs(u)>half || abs(v)>half) break;
                low+=abs(u)+abs(v);
                high+=2*half-(half-abs(u))%2-(half-abs(v))%2;
            }
            if(i<w) {capacity_fail++;continue;}
            assert((k-low)%2==0 && (k-high)%2==0);
            if(k<low) {min_fail++;continue;}
            if(k>high) {max_fail++;continue;}
            lift++;
            if(half>1) continue;
            Row full(n);
            int ref=-1,d=n;
            for(i=0;i<n;i++) {
                full[i]=(a[i%w]+(i%2 ? -1:1)*b[(i+r)%w])/2;
                assert(abs(full[i])<=1);
                if(full[i]) {
                    if(ref<0) ref=i;
                    d=gcd(d,i-ref);
                }
            }
            direct(full);
            if(d==1) proper++;
            if(find(lift_gcd.begin(),lift_gcd.end(),d)==lift_gcd.end()) lift_gcd.push_back(d);
        }
        assert(matched==capacity_fail+min_fail+max_fail+lift);
        if(!lift) verdict="none";
        else if(half>1) verdict="inconclusive";
        else verdict=proper ? "proper":"improper-only";
    }

    template<class T> void seq(const vector<T> &row) const {
        cout<<"[";
        for(size_t i=0;i<row.size();i++) cout<<(i?",":"")<<row[i];
        cout<<"]";
    }

    void run() {
        normalize(); transitions();
        Count total=nodes[root].total;
        assert(total<=max_leaves && total%translates==0);
        if(!total) verdict="none";
        else {
            equations(); enumerate(nodes[root].jump,0,0,0);
            if(!quotient) assert(visited==total && centered==total/translates);
            solutions.assign(distinct.begin(),distinct.end());
            for(const auto &row:solutions) direct(row);
            if(solutions.empty()) verdict="none";
            else if(n==w) direct_rows();
            else parity();
        }
        cout<<"{\"n\":"<<n<<",\"k\":"<<k<<",\"w\":"<<w
            <<",\"scale\":"<<scale<<",\"amplitude\":"<<amplitude<<",\"subgroup\":"<<group.size()
            <<",\"orbits\":"<<m<<",\"tested\":"<<total<<",\"centered\":"<<total/translates
            <<",\"enumerated\":"<<visited<<",\"translate_factor\":"<<translates
            <<",\"survived\":"<<solutions.size()<<",\"parity_matches\":"<<matched
            <<",\"capacity_fail\":"<<capacity_fail<<",\"min_fail\":"<<min_fail
            <<",\"max_fail\":"<<max_fail<<",\"lifts\":"<<lift<<",\"proper\":"<<proper
            <<",\"conclusion\":\""<<verdict<<"\",\"argument\":\""
            <<(solutions.empty()?"projection":n==w?"direct":"parity")<<"\",\"gcd\":";
        sort(lift_gcd.begin(),lift_gcd.end());seq(lift_gcd);
        cout<<"}"<<endl;
    }
};

int main(int argc,char **argv){
#ifdef NDEBUG
#error Compile with assertions
#endif
    ios::sync_with_stdio(false);
    if(argc>2 || (argc==2 && string(argv[1])!="--plain")) return 2;
    int n,k,w;
    while(cin>>n>>k>>w) Audit(n,k,w,argc==1).run();
    return 0;
}
