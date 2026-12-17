// Independent check of positive cases in the same folder as audit.cpp.
// Reuse the projection engine, without invoking the atlas command-line driver.
#define main atlas_audit_entry_point
#include "audit.cpp"
#undef main
#include <map>

struct PositiveCheck : Audit {
    explicit PositiveCheck(int n, int s) : Audit(n,s*s,n/2,true) {
        assert(n%4==2 && s>=2 && n>=s*s);
    }

    void run_classes() {
        normalize();
        transitions();
        assert(nodes[root].total && nodes[root].total<=max_leaves);
        equations();
        enumerate(nodes[root].jump,0,0,0);
        solutions.assign(distinct.begin(),distinct.end());
        vector<Row> odd,twice;
        cout<<"{\"n\":"<<n<<",\"s\":"<<s<<",\"w\":"<<w
            <<",\"candidates\":"<<nodes[root].total<<",\"orbits\":"<<m
            <<",\"rows\":[";
        for(const auto &row:solutions){
            direct(row);
            Row o,d;
            int mu=0;
            if(odd.size()) cout<<",";
            cout<<"\"";
            for(int i=0;i<w;i++){
                int c=row[i];
                assert(abs(c)<=2);
                cout<<char('2'+c);
                mu+=i*c;
                if(abs(c)==1) o.push_back(i);
                if(abs(c)==2) d.push_back(i);
            }
            cout<<"\"";
            assert(mu%w==0);
            odd.push_back(move(o));twice.push_back(move(d));
        }
        cout<<"],\"proper\":[";
        Count total=0;
        map<int,Count> bad;
        // A and B have positive sums and zero first moments. With a relative
        // origin r, the normalized full row has projections A[i] and B[i+r].
        for(int i=0;i<int(solutions.size());i++) for(int j=0;j<int(solutions.size());j++){
            if(odd[i].size()!=odd[j].size()) continue;
            const auto &a=solutions[i];const auto &b=solutions[j];
            for(int r=0;r<w;r++){
                // Equal cardinality lets a single inclusion check certify parity.
                bool ok=true;
                for(int t:odd[i]) if(abs(b[(t+r)%w])!=1){ok=false;break;}
                if(!ok) continue;
                matched++;
                for(int t:twice[i]) if(b[(t+r)%w]){ok=false;break;}
                if(!ok)continue;
                int ref=-1,d=n,weight=0;
                for(int l=0;l<w;l++){
                    int u=a[l],v=b[(l+r)%w];
                    if(!u && !v) continue;
                    int first=(u+((l%2)?-v:v))/2;
                    int second=u-first;
                    assert(abs(first)<=1 && abs(second)<=1);
                    for(int t:{l,l+w}) if(t==l ? first:second) {
                        if(ref<0)ref=t;
                        d=gcd(d,t-ref);
                        weight++;
                    }
                }
                assert(weight==k && d>=1);
                if(d!=1) {bad[d]++;continue;}
                if(total++)cout<<",";
                cout<<"["<<i<<","<<j<<","<<r<<"]";
            }
        }
        cout<<"],\"matched\":"<<matched<<",\"improper\":{";
        bool comma=false;
        for(auto item:bad) {
            if(comma)cout<<",";
            cout<<"\""<<item.first<<"\":"<<item.second;
            comma=true;
        }
        cout<<"}}"<<endl;
    }
};

int main(){
#ifdef NDEBUG
#error Compile with assertions
#endif
    ios::sync_with_stdio(false);
    int n,s;
    while(cin>>n>>s) PositiveCheck(n,s).run_classes();
}
