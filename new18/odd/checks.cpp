// Adversarial arithmetic checks for the grouped character test.
#define main search_main
#include "test.cpp"
#undef main
int main(){
    init();grouped_init();powInv[0]=1;
    for(int i=1;i<=3;i++)powInv[i]=powInv[i-1]*split.front().inv;
    for(int j=0;j<162;j++){
        int a=j;
        while(a%3==0&&ex[j]<4){a/=3;ex[j]++;}
    }
    mt19937_64 random(180246);
    auto evaluate=[&](U q){
        U x=(U(random())<<64|random())%q;
        Cursor c(x);Pieces w(q-x);
        int e=ex[c.mod81+w.mod81];
        U stripped=q;
        for(int i=0;i<e;i++){assert(stripped%3==0);stripped/=3;}
        assert(e==4||stripped%3);
        W b=c.lookup(w);
        if(!(b>>48))assert(b==code(q));
        if(!(b>>48)&&e<4){
            W s=(b&Mask)^(e&1?mx:0);
            int r=b>>K;
            if(e&&e!=3)r=cv[e][r%6561]+ch[e][r/6561];
            assert(code(stripped)==s+(W(r)<<K));
        }
        for(auto&t:test)assert(t.red(q)==q%t.p);
        return bitcheck(q,b,e);
    };
    auto admissible=[](int p){
        for(int x=1;x<p;x++)if((x*x+11)%p==0)return true;
        return false;
    };
    vector<W> p;
    for(int n=3;n<5000;n+=2){
        bool prime=true;
        for(int d=3;d*d<=n;d+=2)if(n%d==0)prime=false;
        if(prime&&admissible(n))p.push_back(n);
    }
    int small=0;
    for(int i=1;i<50000;i+=2){
        int r=i;
        bool positive=true;
        for(int d=3;d*d<=r;d+=2)if(r%d==0){
            if(!admissible(d)){positive=false;break;}
            int v=0;
            while(r%d==0){r/=d;v++;}
            if(d!=3&&v==1){positive=false;break;}
        }
        if(r>1&&r!=3)positive=false;
        if(positive){assert(evaluate(i));small++;}
    }
    for(int i=0;i<200000;i++){
        U q=(U(random())<<64|random())%((U(1)<<123)-1)+1;q|=1;
        bool admissible=true;
        for(auto&t:test)if(q%t.p==0&&(t.p==11||t.sf[(t.p-(11%t.p))%t.p]!=0))admissible=false;
        if(admissible)assert(evaluate(q)==check(q));
    }
    for(int i=0;i<50000;i++){
        // Positive and negative inputs with large square and cube divisors.
        U z=1,base=(U(1)<<123)-1;
        int steps=i%7;
        for(int j=0;j<steps;j++)z*=3;
        int fail=0;
        for(int j=0;j<12;j++){
            U v=p[random()%p.size()];
            if(v==3||v==5||v==137)continue;
            U t=v*v*(random()%2?v:1);
            if(z>base/t){fail++;continue;}
            z*=t;
        }
        assert(evaluate(z));
        if(z<=base/5)assert(!evaluate(5*z));
        if(z<=base/137)assert(!evaluate(137*z));
    }
    for(unsigned p:{5,23,31,37,47,53,59,67,71,89,97,103,113,137}){
        assert(admissible(p));
        assert(evaluate(p*p)&&evaluate(p*p*p)&&!evaluate(p));
    }
    cout<<"small positives "<<small<<" packed trials 200000 planted positives 50000"<<endl;
}
