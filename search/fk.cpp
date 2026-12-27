// Amas de Dzugutov modifies : coupes de phases de Frank-Kasper et de pavages carre-triangle,
// recuit sur reseau, relaxation L-BFGS, puis recuit sur les sites reels (atomes + sites de surface).
// usage : fk MODE Nmin Nmax secondes graine dossier_sortie [dossier_depart]
//   MODE c : depart cristaux/pavages ; p : voisinage du dossier_sortie (N+-3) ; e : pareil depuis dossier_depart
#include <bits/stdc++.h>
#include <unistd.h>
using namespace std;
typedef vector<array<double,3>> P;
static mt19937_64 rg;
static double U(){return uniform_real_distribution<double>(0,1)(rg);}
static const double A=3.0,c_=0.52,a_=1.65,B=2.109,d_=0.55,b_=1.94;
static inline double V(double r,double*dv=0){
  if(r>=b_-1e-9){if(dv)*dv=0;return 0;}
  double t=1/(r-b_),e=B*exp(d_*t),v=e,g=-e*d_*t*t;
  if(r<a_-1e-9){double s=1/(r-a_),q=exp(c_*s),r2=1/(r*r),r4=r2*r2;v+=A*(r4-B)*q;g+=-4*A*r4/r*q-A*(r4-B)*q*c_*s*s;}
  if(dv)*dv=g;return v;}
static double J(double r){return r<0.6?60.0:V(r);}
static double d2(const array<double,3>&p,const array<double,3>&q){double x=p[0]-q[0],y=p[1]-q[1],z=p[2]-q[2];return x*x+y*y+z*z;}
// energie/gradient avec liste de voisins
struct Ev{vector<pair<int,int>>nl;P ref;
 void build(const P&x){ref=x;nl.clear();int n=x.size();for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(d2(x[i],x[j])<2.34*2.34)nl.push_back({i,j});}
 double eg(const P&x,P&g){int n=x.size();if((int)ref.size()!=n)build(x);else{double m=0;for(int i=0;i<n;i++)m=max(m,d2(x[i],ref[i]));if(m>0.0399)build(x);}
  g.assign(n,{0,0,0});double E=0;
  for(auto&pr:nl){auto&p=x[pr.first];auto&q=x[pr.second];double r2=d2(p,q);if(r2>=b_*b_)continue;double r=max(sqrt(r2),0.3),dv;E+=V(r,&dv);dv/=r;
   for(int k=0;k<3;k++){double f=dv*(p[k]-q[k]);g[pr.first][k]+=f;g[pr.second][k]-=f;}}
  return E;}};
static double dot(const P&a,const P&b){double s=0;for(size_t i=0;i<a.size();i++)for(int k=0;k<3;k++)s+=a[i][k]*b[i][k];return s;}
static double relax(P&x,double tol=1e-5,int maxit=600){
  Ev ev;P g,gn,xn;int n=x.size();double E=ev.eg(x,g);deque<pair<P,P>>H;
  for(int it=0;it<maxit;it++){double gg=sqrt(dot(g,g));if(gg<tol)break;
   P q=g;vector<double>al(H.size());
   for(int i=H.size()-1;i>=0;i--){al[i]=dot(H[i].first,q)/dot(H[i].first,H[i].second);for(int u=0;u<n;u++)for(int k=0;k<3;k++)q[u][k]-=al[i]*H[i].second[u][k];}
   double sc=H.empty()?0.005:dot(H.back().first,H.back().second)/dot(H.back().second,H.back().second);
   for(auto&v:q)for(int k=0;k<3;k++)v[k]*=sc;
   for(size_t i=0;i<H.size();i++){double be=dot(H[i].second,q)/dot(H[i].first,H[i].second);for(int u=0;u<n;u++)for(int k=0;k<3;k++)q[u][k]+=(al[i]-be)*H[i].first[u][k];}
   double sl=dot(q,g);if(sl<=0){H.clear();for(int u=0;u<n;u++)for(int k=0;k<3;k++)q[u][k]=0.005*g[u][k];sl=dot(q,g);}
   double mx=0;for(auto&v:q)mx=max(mx,v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);mx=sqrt(mx);double st=mx>0.15?0.15/mx:1;bool ok=false;
   for(int ls=0;ls<12;ls++){xn=x;for(int u=0;u<n;u++)for(int k=0;k<3;k++)xn[u][k]-=st*q[u][k];double En=ev.eg(xn,gn);
    if(En<=E-1e-4*st*sl+1e-12){P s=xn,y=gn;for(int u=0;u<n;u++)for(int k=0;k<3;k++){s[u][k]-=x[u][k];y[u][k]-=g[u][k];}
      if(dot(s,y)>1e-14){H.push_back({s,y});if(H.size()>10)H.pop_front();}
      x=xn;g=gn;E=En;ok=true;break;}
    st*=0.3;}
   if(!ok){if(H.empty())break;H.clear();}}
  return E;}
// recuit a N fixe sur un ensemble de sites
struct Lat{int M;P s;vector<vector<pair<int,float>>>nb;vector<char>o;vector<double>h;vector<int>oc,va;vector<int>pos;double E;
 void init(const P&S){s=S;M=s.size();nb.assign(M,{});for(int i=0;i<M;i++)for(int j=i+1;j<M;j++){double r2=d2(s[i],s[j]);if(r2<b_*b_){float v=J(sqrt(r2));if(fabs(v)>1e-7){nb[i].push_back({j,v});nb[j].push_back({i,v});}}}
  o.assign(M,0);h.assign(M,0);oc.clear();va.clear();pos.assign(M,0);for(int i=0;i<M;i++){pos[i]=i;va.push_back(i);}E=0;}
 void flip(int i){if(!o[i]){E+=h[i];o[i]=1;for(auto&p:nb[i])h[p.first]+=p.second;int k=pos[i];va[k]=va.back();pos[va[k]]=k;va.pop_back();pos[i]=oc.size();oc.push_back(i);}
  else{E-=h[i];o[i]=0;for(auto&p:nb[i])h[p.first]-=p.second;int k=pos[i];oc[k]=oc.back();pos[oc[k]]=k;oc.pop_back();pos[i]=va.size();va.push_back(i);}}
 void toN(int N){while((int)oc.size()>N){int b=oc[0];for(int i:oc)if(h[i]+0.3*U()>h[b])b=i;flip(b);}
  while((int)oc.size()<N&&!va.empty()){int b=va[0];double hb=1e9;for(int i:va){double v=h[i]+0.3*U();if(v<hb){hb=v;b=i;}}flip(b);}}
 double pij(int i,int j){double r2=d2(s[i],s[j]);return r2<b_*b_?J(sqrt(r2)):0;}
 void sa(double T0,double T1,long steps){vector<char>bo=o;double bE=E;vector<int>c;int cl=0;
  for(long t=0;t<steps;t++){double T=T0*pow(T1/T0,(double)t/steps);
   if(t%2000==0||cl<=0){c.clear();for(int i:va)if(h[i]<-1.5)c.push_back(i);if(c.empty())break;cl=60;}
   int j=c[rg()%c.size()];if(o[j])continue;int i=oc[rg()%oc.size()];
   if(h[i]<-9&&U()<0.8)continue;
   double dE=h[j]-h[i];if(dE>12*T+4)continue;dE-=pij(i,j);
   if(dE<=0||U()<exp(-dE/T)){flip(i);flip(j);cl--;if(E<bE-1e-6&&T<0.5*T0+1e-9){bE=E;bo=o;}else if(E<bE-1e-6){bE=E;bo=o;}}}
  for(int i=0;i<M;i++)if(o[i]&&!bo[i])flip(i);for(int i=0;i<M;i++)if(!o[i]&&bo[i])flip(i);
  // descente finale
  for(int r=0;r<200;r++){double bd=-1e-7;int bi=-1,bj=-1;for(int i:oc)if(h[i]>-9)for(int j:va)if(h[j]<-1.5){double dE=h[j]-h[i];if(dE<bd+1.2){dE-=pij(i,j);if(dE<bd){bd=dE;bi=i;bj=j;}}}if(bi<0)break;flip(bi);flip(bj);}}
 P get(){P x;for(int i:oc)x.push_back(s[i]);return x;}};
struct Ph{string n;double L[3];P f;};static vector<Ph>phs;
static void rot(P&s){double q[4],n=0;normal_distribution<double>G;for(double&v:q){v=G(rg);n+=v*v;}n=sqrt(n);for(double&v:q)v/=n;
 double w=q[0],x=q[1],y=q[2],z=q[3];double R[3][3]={{1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)},{2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)},{2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)}};
 for(auto&p:s){array<double,3>t;for(int i=0;i<3;i++)t[i]=R[i][0]*p[0]+R[i][1]*p[1]+R[i][2]*p[2];p=t;}}
static P crystal(const Ph&ph,double R){P s;double o[3];for(double&v:o)v=U();int K[3];for(int k=0;k<3;k++)K[k]=ceil(R/ph.L[k])+1;
 for(int i=-K[0];i<=K[0];i++)for(int j=-K[1];j<=K[1];j++)for(int k=-K[2];k<=K[2];k++)for(auto&f:ph.f){array<double,3>p={(i+f[0]-o[0])*ph.L[0],(j+f[1]-o[1])*ph.L[1],(k+f[2]-o[2])*ph.L[2]};if(p[0]*p[0]+p[1]*p[1]+p[2]*p[2]<R*R)s.push_back(p);}
 return s;}
// pavage carre-triangle aleatoire decore (couleur d'arete = parite de la direction, multiples de 30 degres)
static bool tiling(double a,double c,double R,double ps,P&out){
 struct Vx{double x,y;int f;};vector<Vx>v;v.push_back({0,0,0});vector<vector<int>>tiles;vector<int>tdir;
 double cx=(U()-.5)*1.0,cy=(U()-.5)*1.0,Rt=R/a+0.3;
 auto D=[](int k){double t=k*M_PI/6;return make_pair(cos(t),sin(t));};
 auto find=[&](double x,double y)->int{for(size_t i=0;i<v.size();i++){double r=hypot(v[i].x-x,v[i].y-y);if(r<1e-6)return i;if(r<0.99)return -2;}return -1;};
 for(int it=0;it<2000;it++){int b=-1;double bd=1e9;for(size_t i=0;i<v.size();i++)if(v[i].f!=4095){double r=hypot(v[i].x-cx,v[i].y-cy);if(r<bd){bd=r;b=i;}}
  if(b<0||bd>Rt)break;
  int f=v[b].f,st=-1;if(f==0)st=rg()%12;else for(int k=0;k<12;k++)if(!(f>>k&1)&&(f>>((k+11)%12)&1)){st=k;break;}
  bool sq=U()<ps,done=false;
  for(int tr=0;tr<2&&!done;tr++,sq=!sq){int ns=sq?4:3,w=sq?3:2;double x=v[b].x,y=v[b].y;int dir=st;vector<int>id;vector<array<double,2>>np;vector<int>dirs;bool ok=true;
   for(int e=0;e<ns&&ok;e++){int k=find(x,y);if(k==-2)ok=false;id.push_back(k);np.push_back({x,y});dirs.push_back(dir);
     if(ok&&k>=0){int nf=v[k].f;for(int q=0;q<w;q++){int s=(dir+q)%12;if(nf>>s&1)ok=false;nf|=1<<s;}
       if(ok)for(int s=0;s<12;s++)if(!(nf>>s&1)&&(nf>>((s+11)%12)&1)&&(nf>>((s+1)%12)&1))ok=false;}
     auto u=D(dir);x+=u.first;y+=u.second;dir=(dir+12-0+ (sq?3:4))%12;}
   if(!ok)continue;
   for(int e=0;e<ns;e++){if(id[e]<0){id[e]=v.size();v.push_back({np[e][0],np[e][1],0});}for(int q=0;q<w;q++)v[id[e]].f|=1<<((dirs[e]+q)%12);}
   tiles.push_back(id);tdir.push_back(st);done=true;}
  if(!done)return false;}
 vector<array<double,3>>col;// x,y,z/c
 auto add=[&](double x,double y,double z){for(auto&q:col)if(hypot(q[0]-x,q[1]-y)<1e-4&&fabs(q[2]-z)<1e-4)return;col.push_back({x,y,z});};
 for(auto&w:v){add(w.x,w.y,.25);add(w.x,w.y,.75);}
 for(size_t t=0;t<tiles.size();t++){auto&T=tiles[t];int n=T.size();double mx=0,my=0;for(int i:T){mx+=v[i].x/n;my+=v[i].y/n;}
  for(int e=0;e<n;e++){auto&p=v[T[e]];auto&q=v[T[(e+1)%n]];int k=(int)llround(atan2(q.y-p.y,q.x-p.x)/(M_PI/6));k=((k%12)+12)%12;double z=(k&1)?.5:0;double ex=(p.x+q.x)/2,ey=(p.y+q.y)/2;add(ex,ey,z);
   if(n==4)add((ex+mx)/2,(ey+my)/2,z==0?.5:0);else if(e==0)add(mx,my,z==0?.5:0);}}
 out.clear();double oz=U();int K=ceil(R/c)+1;for(auto&q:col)for(int k=-K;k<=K;k++){array<double,3>p={(q[0]-cx)*a,(q[1]-cy)*a,(q[2]+k-oz)*c};if(p[0]*p[0]+p[1]*p[1]+p[2]*p[2]<R*R)out.push_back(p);}
 return true;}
// sites de surface : points a ~1.12 de trois atomes proches
static P caps(const P&x){int n=x.size();vector<vector<int>>nb(n);P c;for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j&&d2(x[i],x[j])<1.55*1.55)nb[i].push_back(j);
 vector<vector<int>>nn(n);for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(d2(x[i],x[j])<2.3*2.3)nn[i].push_back(j);
 const double r0=1.12;
 for(int i=0;i<n;i++)if((int)nb[i].size()<13)for(int j:nb[i])if(j>i)for(int k:nb[i])if(k>j&&d2(x[j],x[k])<1.6*1.6){
  double u[3],w[3],nx[3];for(int q=0;q<3;q++){u[q]=x[j][q]-x[i][q];w[q]=x[k][q]-x[i][q];}
  nx[0]=u[1]*w[2]-u[2]*w[1];nx[1]=u[2]*w[0]-u[0]*w[2];nx[2]=u[0]*w[1]-u[1]*w[0];
  double uu=u[0]*u[0]+u[1]*u[1]+u[2]*u[2],ww=w[0]*w[0]+w[1]*w[1]+w[2]*w[2],uw=u[0]*w[0]+u[1]*w[1]+u[2]*w[2],n2=uu*ww-uw*uw;if(n2<1e-6)continue;
  double al=ww*(uu-uw)/(2*n2),be=uu*(ww-uw)/(2*n2);double cc[3];for(int q=0;q<3;q++)cc[q]=al*u[q]+be*w[q];
  double h2=r0*r0-(cc[0]*cc[0]+cc[1]*cc[1]+cc[2]*cc[2]);if(h2<0.05)continue;double hh=sqrt(h2/n2);
  for(int sg=-1;sg<=1;sg+=2){array<double,3>p;for(int q=0;q<3;q++)p[q]=x[i][q]+cc[q]+sg*hh*nx[q];
   bool ok=true;for(int q:nn[i])if(d2(p,x[q])<0.92*0.92){ok=false;break;}
   if(!ok)continue;for(auto&t:c)if(d2(t,p)<0.12*0.12){ok=false;break;}if(ok)c.push_back(p);}}
 // ajustement court de chaque site
 for(auto&p:c)for(int it=0;it<8;it++){double g[3]={0,0,0};for(auto&q:x){double r2=d2(p,q);if(r2<b_*b_&&r2>.3){double r=sqrt(r2),dv;V(r,&dv);for(int k=0;k<3;k++)g[k]+=dv/r*(p[k]-q[k]);}}double gm=sqrt(g[0]*g[0]+g[1]*g[1]+g[2]*g[2]);double st=min(0.01,0.05/(gm+1e-9));for(int k=0;k<3;k++)p[k]-=st*g[k];}
 return c;}
static string dir;static double tend;static double now(){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();}
static double readE(const string&f){ifstream i(f);double e=0;i>>e;return e;}
static bool readX(const string&f,P&x,double&e,int N,bool hdr){ifstream i(f);if(!i)return false;x.clear();if(hdr){string l;getline(i,l);e=atof(l.c_str());}array<double,3>p;while(i>>p[0]>>p[1]>>p[2])x.push_back(p);return (int)x.size()==N;}
static map<int,double>loc;
static double bestE(int N){return min(readE(dir+"/"+to_string(N)+".txt"),0.0);}
static bool save(const P&x,double E,const string&src){int N=x.size();if(E>=bestE(N)-1e-6)return false;string t=dir+"/tmp"+to_string(getpid());{ofstream o(t);o.precision(15);o<<E<<" "<<src<<"\n";for(auto&p:x)o<<p[0]<<" "<<p[1]<<" "<<p[2]<<"\n";}rename(t.c_str(),(dir+"/"+to_string(N)+".txt").c_str());return true;}
static double refine(P&x,double E,int N,int iters,const string&src){P cur=x;double Ec=E;int stall=0;
 for(int it=0;it<iters&&now()<tend&&stall<iters/2+4;it++){P s=cur,c=caps(cur);s.insert(s.end(),c.begin(),c.end());Lat L;L.init(s);for(size_t i=0;i<cur.size();i++)L.flip(i);
  if((int)cur.size()!=N)L.toN(N);
  double T=0.15+0.7*U();
  if(U()<0.25){ // enlever une tranche ou une calotte puis reboucher
    double q[3];normal_distribution<double>G;for(double&v:q)v=G(rg);vector<pair<double,int>>pr;for(int i:L.oc)pr.push_back({q[0]*s[i][0]+q[1]*s[i][1]+q[2]*s[i][2],i});sort(pr.begin(),pr.end());int k=1+rg()%(N/8);for(int i=0;i<k;i++)L.flip(pr[i].second);L.toN(N);}
  L.sa(T,0.08,150000);P y=L.get();double Ey=relax(y,1e-4,300);
  if(Ey<Ec-1e-6||(int)cur.size()!=N||U()<exp(-(Ey-Ec)/0.25)){cur=y;Ec=Ey;}
  if(Ey<E-1e-5||(int)x.size()!=N){E=Ey;x=y;stall=0;}else stall++;}
 E=relax(x,1e-8,1500);save(x,E,src);return E;}
int main(int c,char**v){char mode=v[1][0];int N0=atoi(v[2]),N1=atoi(v[3]);tend=now()+atof(v[4]);rg.seed(atoll(v[5])*7919+13);dir=v[6];string from=c>7?v[7]:dir;
 {ifstream i("phases.txt");Ph p;int n;while(i>>p.n>>n>>p.L[0]>>p.L[1]>>p.L[2]){p.f.resize(n);for(auto&q:p.f)i>>q[0]>>q[1]>>q[2];phs.push_back(p);}}
 double a15=2.1;for(auto&p:phs)if(p.n=="A15")a15=p.L[0];long nr=0;map<string,int>cnt;
 if(mode=='b'){ // banc : relaxe un amas public
   P x;double e;int N=N0;readX(from+"/"+to_string(N)+".txt",x,e,N,false);double t=now();Ev ev;P g;printf("E0 %.9f\n",ev.eg(x,g));for(int r=0;r<20;r++){P y=x;for(auto&p:y)for(double&q:p)q+=0.1*(U()-.5);e=relax(y,1e-4,300);}printf("relax %.9f  %.1f ms\n",e,(now()-t)*50);
   printf("caps %zu\n",caps(x).size());for(auto&p:phs){P s=crystal(p,6);printf("%s sites %zu\n",p.n.c_str(),s.size());}
   int ok=0;P s;for(int i=0;i<200;i++)ok+=tiling(a15,a15,6,0.5,s);printf("pavages %d/200 sites %zu\n",ok,s.size());return 0;}
 while(now()<tend){
  if(mode=='c'){string src;P s;double R=5.6;
   if(U()<0.45){auto&p=phs[rg()%phs.size()];s=crystal(p,R);src=p.n;}
   else{double ps=U();double f=0.99+0.02*U();int t=0;while(!tiling(a15*f,a15*f,R,ps,s)&&++t<5000);if(t>=5000)continue;src="pavage";}
   Lat L;L.init(s);int N=N0+rg()%(N1-N0+1);{ // depart : boule/ellipsoide
     double ax[3];for(double&q:ax)q=0.8+0.4*U();vector<pair<double,int>>o;for(int i=0;i<L.M;i++)o.push_back({s[i][0]*s[i][0]*ax[0]+s[i][1]*s[i][1]*ax[1]+s[i][2]*s[i][2]*ax[2],i});sort(o.begin(),o.end());if((int)o.size()<N+50)continue;for(int i=0;i<N;i++)L.flip(o[i].second);}
   L.sa(1.2,0.1,1500000);
   int sgn=U()<.5?1:-1;
   for(int k=0;k<12&&now()<tend;k++,N+=sgn){if(N<N0||N>N1)break;if(k){L.toN(N);L.sa(0.6,0.1,300000);}
     P x=L.get();double E=relax(x,1e-4,400);nr++;double b=bestE(N);save(x,E,src);
     if(E<b+1.2)refine(x,E,N,E<b+0.3?24:8,src);}
  }else{int N=N0+rg()%(N1-N0+1);int M=N+(int)(rg()%7)-3;P x;double e=0;bool h=from==dir;if(M<4||!readX(from+"/"+to_string(M)+".txt",x,e,M,h))continue;string src=h?"":"public";if(h){ifstream i(from+"/"+to_string(M)+".txt");string l;getline(i,l);size_t q=l.find(' ');if(q!=string::npos)src=l.substr(q+1);}
   double E=M==N?(e<0?e:relax(x)):0;refine(x,E,N,16,src);nr++;}
 }
 return 0;}
