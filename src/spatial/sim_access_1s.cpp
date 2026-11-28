#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
#include <omp.h>
using namespace std;
constexpr int LATTICE=5000,A1=20,A2=30,MAXRODS=LATTICE/A1,NSNAP=1801,NCHAN=6,NLABEL=0;
constexpr double KA=1e-4,KD=1e-3;
struct RNG{using result_type=uint64_t;uint64_t s;RNG(uint64_t a):s(a){}static constexpr uint64_t min(){return 0;}static constexpr uint64_t max(){return UINT64_MAX;}uint64_t operator()(){s+=0x9e3779b97f4a7c15ULL;uint64_t z=s;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}double u(){return ((*this)()>>11)*0x1.0p-53;}int pick(int n){return uniform_int_distribution<int>(0,n-1)(*this);}};
struct Result{vector<int16_t>snap;array<uint64_t,5>totals{};
#ifdef ACCESS_VALIDATION
 vector<array<int16_t,MAXRODS+1>> debug_g;vector<array<uint8_t,MAXRODS>> debug_lab;
#endif
};
Result simulate(double D,int ic,double k12,double k21,uint64_t seed,double ka=KA,double kd=KD){
 RNG rng(seed);int n1=ic==0?0:6,n2=ic==0?0:6,N=n1+n2,g[MAXRODS+1]={0},lab[MAXRODS]={0};fill(lab,lab+n1,1);fill(lab+n1,lab+N,2);shuffle(lab,lab+N,rng);int G=LATTICE-A1*n1-A2*n2;
 if(ic==1)g[N]=G;else{vector<int>p(G+N);for(int i=0;i<G+N;i++)p[i]=i;for(int i=0;i<N;i++)swap(p[i],p[i+rng.pick(G+N-i)]);sort(p.begin(),p.begin()+N);int prev=-1;for(int i=0;i<N;i++){g[i]=p[i]-prev-1;prev=p[i];}g[N]=G+N-prev-1;}
 const double B=ka*(LATTICE-A1+1);auto clock=[&](){double C=B+kd*n1+k12*n1+k21*n2;return -log(max(rng.u(),0x1p-53))/C;};
 Result out;out.snap.reserve((size_t)NSNAP*NCHAN);double t=0,next=clock();
 for(int ti=0;ti<NSNAP;ti++){double target=ti;while(t<target){double stop=min(target,next),dt=stop-t;if(N&&D){poisson_distribution<long long>q(2*D*N*dt);long long z=q(rng);for(long long j=0;j<z;j++){int k=rng.pick(2*N),i=k/2;if(k&1){if(g[i+1]){g[i+1]--;g[i]++;out.totals[4]++;}}else if(g[i]){g[i]--;g[i+1]++;out.totals[4]++;}}}t=stop;if(t>=next){double u=rng.u()*(B+kd*n1+k12*n1+k21*n2);int type=-1,j=-1,slot=-1;if(u<B){int slots=0;for(int i=0;i<=N;i++)slots+=max(0,g[i]-A1+1);if(rng.u()*(LATTICE-A1+1)<slots){slot=rng.pick(slots);for(j=0;j<=N;j++){int c=max(0,g[j]-A1+1);if(slot<c)break;slot-=c;}type=0;}}else if((u-=B)<kd*n1){int p=rng.pick(n1);for(j=0;j<N;j++)if(lab[j]==1&&p--==0)break;type=1;}else if((u-=kd*n1)<k12*n1){int p=rng.pick(n1);for(j=0;j<N;j++)if(lab[j]==1&&p--==0)break;if(g[j+1]>=10)type=2;}else if(n2){int p=rng.pick(n2);for(j=0;j<N;j++)if(lab[j]==2&&p--==0)break;type=3;}if(type>=0){if(type==0){int old=g[j];for(int z=N;z>j;z--)lab[z]=lab[z-1];for(int z=N+1;z>j+1;z--)g[z]=g[z-1];lab[j]=1;g[j]=slot;g[j+1]=old-A1-slot;n1++;N++;}if(type==1){g[j]+=A1+g[j+1];for(int z=j;z<N-1;z++)lab[z]=lab[z+1];for(int z=j+1;z<N;z++)g[z]=g[z+1];n1--;N--;}if(type==2){lab[j]=2;g[j+1]-=10;n1--;n2++;}if(type==3){lab[j]=1;g[j+1]+=10;n2--;n1++;}out.totals[type]++;}next=t+clock();}}int covered=A1*n1+A2*n2,a10=0,a20=0,a30=0;for(int i=0;i<=N;i++){assert(g[i]>=0);a10+=max(0,g[i]-9);a20+=max(0,g[i]-19);a30+=max(0,g[i]-29);}assert(covered+accumulate(g,g+N+1,0)==LATTICE);out.snap.push_back(covered);out.snap.push_back(n1);out.snap.push_back(n2);out.snap.push_back(a10);out.snap.push_back(a20);out.snap.push_back(a30);
#ifdef ACCESS_VALIDATION
 array<int16_t,MAXRODS+1> gg{};array<uint8_t,MAXRODS> ll{};for(int i=0;i<=MAXRODS;i++)gg[i]=g[i];for(int i=0;i<MAXRODS;i++)ll[i]=lab[i];out.debug_g.push_back(gg);out.debug_lab.push_back(ll);
#endif
 }
 return out;
}
int main(int argc,char**argv){assert(argc==8||argc==10);double D=stod(argv[1]),k12=stod(argv[3]),k21=stod(argv[4]);double ka=argc==10?stod(argv[8]):KA,kd=argc==10?stod(argv[9]):KD;int ic=stoi(argv[2]),rep=stoi(argv[5]);string stem=argv[6];uint64_t seed=stoull(argv[7]);vector<Result>all(rep);
 #pragma omp parallel for schedule(dynamic)
 for(int r=0;r<rep;r++)all[r]=simulate(D,ic,k12,k21,seed+r,ka,kd);
 ofstream snap(stem+".bin",ios::binary);array<uint64_t,5>total{};for(auto&r:all){snap.write((char*)r.snap.data(),r.snap.size()*sizeof(int16_t));for(int i=0;i<5;i++)total[i]+=r.totals[i];}ofstream csv(stem+"_totals.csv");csv<<"binding,unbinding,expansion,contraction,diffusion\n";for(int i=0;i<5;i++)csv<<total[i]<<(i==4?'\n':',');cerr<<stem<<" DONE\n";}
