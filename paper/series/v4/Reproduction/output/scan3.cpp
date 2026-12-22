// Signed square test for 3 | J and 5 not dividing J. Uses the same bit kernel as scan.cpp.
#ifndef CONTROL3
#define main scanner_5_entry
#include "scan.cpp"
#undef main
#endif
array<vector<int>,135> rules3(bool ea,U X){
 int dy=ea?8:4;
 step=dy*27*(Y%5?5:1);
 array<vector<int>,135> R;
 for(int j=1;j<135;j++){
   if(j%3==0||j%5==0)continue;
   int a=X%27*fifth(j%27,27)%27;
   int A=X%25*fifth(j%25,25)%25;
   for(int r=0;r<step;r++){
     if(r%dy!=(ea?Y%8:2))continue;
     if((a+Y%27*fifth(r%27,27))%27!=9)continue;
     if(Y%5&&r%5==0)continue;
     int C=Y%25*fifth(r%25,25)%25;
     if((A+C)%5!=1&&(A+C)%5!=4)continue;
     if(X%5&&Y%5&&(A==C||A==2*C%25||A==13*C%25))continue;
     R[j].push_back(r);
   }
   assert(R[j].size()<=2);
 }
 return R;
}
int main(){
 static_assert(sizeof(unsigned long)==8);
 vector<window> jobs;
 int end=0;window z;
 while(cin>>z.side>>z.x>>z.y>>z.i>>z.u0>>z.u1>>z.v0>>z.v1){
   assert(z.u1<(1<<30)&&z.v1<(1<<28)&&z.u0>0&&z.v0>0&&z.v0<=z.v1);
   jobs.push_back(z);end=max(end,z.u1);
 }
 assert(cin.eof()&&end>0);
 vector<bool> ok(end,true);
 for(int i=2;i*i<end;i++)for(int j=0;j<end;j+=i*i)ok[j]=false;
 U lastY=0;int lastStep=-1;
 Counters grand;
 size_t pos=0;
 while(pos<jobs.size()){
   size_t lim=pos+1;
   while(lim<jobs.size()&&jobs[lim].side==jobs[pos].side&&jobs[lim].x==jobs[pos].x&&jobs[lim].y==jobs[pos].y)++lim;
   char s=jobs[pos].side;
   bool ea=s=='A';
   U X=jobs[pos].x;Y=jobs[pos].y;
   int stride=ea?4:8,offset=ea?2:X%8;
   assert(X%3&&Y%3&&(X%5||Y%5));
   auto R=rules3(ea,X);
   if(lastY!=Y||lastStep!=step){init_tables(M{});init_tables(N{});lastY=Y;lastStep=step;}
   Counters sum;
   for(size_t t=pos;t<lim;t++){
     const auto &w=jobs[t];
     int u0=w.u0+mod(offset-w.u0,stride);
     #pragma omp parallel
     {
      Counters n;
      #pragma omp for schedule(dynamic,128)
      for(int u=u0;u<w.u1;u+=stride){
        int j=u%135;
        if(R[j].empty()||!ok[u]||gcd(U(u),X)!=1||gcd(U(u),Y)!=1)continue;
        for(int r:R[j])scan(X,u,r,w.v0,w.v1,n,t==pos&&u-u0<5*stride,M{},N{});
      }
      #pragma omp critical
      sum+=n;
     }
   }
   cout<<s<<" "<<X<<" "<<Y<<" "<<(lim-pos)<<" "<<sum.rows<<" "<<sum.positions<<" "<<sum.survivors<<" "<<sum.checks<<" "<<sum.squares<<endl;
   assert(sum.squares==0);grand+=sum;pos=lim;
 }
 cerr<<"Total "<<grand.rows<<" "<<grand.positions<<" "<<grand.survivors<<" "<<grand.checks<<" "<<grand.squares<<endl;
 return 0;
}
