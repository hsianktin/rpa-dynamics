#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>
#include <omp.h>

// Optional read-only observer; disabled builds do not evaluate hook arguments.
#ifdef GAP_LIFECYCLE_OBSERVER
#include "../larged/notes/gap_lifecycle_data/observer.hpp"
#define GAP_INITIAL(g,lab,N) gap_observer::Observer gap_obs(seed,D); gap_obs.initial(g,lab,N)
#define GAP_CHANGED(kind,rod,lo,hi,hop,g,lab,N,ns,nl) gap_obs.changed(kind,rod,lo,hi,hop,g,lab,N,ns,nl)
#define GAP_BATCH(lo,hi,z,ns,nl) gap_obs.batch(lo,hi,z,ns,nl)
#define GAP_SNAPSHOT(time,g,lab,N,ns,nl) gap_obs.snapshot(time,g,lab,N,ns,nl)
#else
#define GAP_INITIAL(...) do {} while(false)
#define GAP_CHANGED(...) do {} while(false)
#define GAP_SNAPSHOT(...) do {} while(false)
#define GAP_BATCH(...) do {} while(false)
#endif

using namespace std;
// Build-time experiment parameters.  Defaults preserve the original Fig.3
// production run exactly; new experiments only need compiler definitions.
#ifndef LATTICE
#define LATTICE 5000
#endif
#ifndef NSNAP
#define NSNAP 1801
#endif
#ifndef SNAP_DT
#define SNAP_DT 1.0
#endif
#ifndef INITIAL_N1
#define INITIAL_N1 6
#endif
#ifndef INITIAL_N2
#define INITIAL_N2 6
#endif
constexpr int A1=20,A2=30,MAXRODS=LATTICE/A1,NCHAN=5,NLABEL=0;
#ifndef KA
#define KA 1e-4
#endif
#ifndef KD
#define KD 1e-3
#endif
constexpr double KA_VALUE=KA,KD_VALUE=KD;
struct RNG{using result_type=uint64_t;uint64_t s;RNG(uint64_t a):s(a){}static constexpr uint64_t min(){return 0;}static constexpr uint64_t max(){return UINT64_MAX;}uint64_t operator()(){s+=0x9e3779b97f4a7c15ULL;uint64_t z=s;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}double u(){return ((*this)()>>11)*0x1.0p-53;}int pick(int n){return uniform_int_distribution<int>(0,n-1)(*this);}};
struct Result{vector<int16_t>snap;array<uint64_t,5>totals{};};
Result simulate(double D,int ic,double k12,double k21,uint64_t seed,double ka=KA_VALUE,double kd=KD_VALUE,double fold=1.0){
 RNG rng(seed);int n1=ic==0?0:INITIAL_N1,n2=ic==0?0:INITIAL_N2;
 if (n1<0 || n2<0 || n1+n2>MAXRODS || A1*n1+A2*n2>LATTICE)
   throw invalid_argument("initial rod counts do not fit the configured lattice");
 int N=n1+n2,g[MAXRODS+1]={0},lab[MAXRODS]={0};fill(lab,lab+n1,1);fill(lab+n1,lab+N,2);shuffle(lab,lab+N,rng);int G=LATTICE-A1*n1-A2*n2;
 if(ic==1)g[N]=G;else{vector<int>p(G+N);for(int i=0;i<G+N;i++)p[i]=i;for(int i=0;i<N;i++)swap(p[i],p[i+rng.pick(G+N-i)]);sort(p.begin(),p.begin()+N);int prev=-1;for(int i=0;i<N;i++){g[i]=p[i]-prev-1;prev=p[i];}g[N]=G+N-prev-1;}
 double current_ka=ka;auto total_rate=[&](){return current_ka*(LATTICE-A1+1)+kd*n1+k12*n1+k21*n2;};auto clock=[&](){return -log(max(rng.u(),0x1p-53))/total_rate();};
 GAP_INITIAL(g,lab,N);
 Result out;out.snap.reserve((size_t)NSNAP*NCHAN);double t=0,next=clock();
 for(int ti=0;ti<NSNAP;ti++){double target=ti*SNAP_DT;while(t<target){double stop=min(target,next);if(fold!=1.0&&t<1800.0)stop=min(stop,1800.0);double dt=stop-t;if(N&&D){poisson_distribution<long long>q(2*D*N*dt);long long z=q(rng);GAP_BATCH(t,stop,z,n1,n2);for(long long j=0;j<z;j++){int k=rng.pick(2*N),i=k/2;if(k&1){if(g[i+1]){g[i+1]--;g[i]++;out.totals[4]++;GAP_CHANGED("diffusion",i,t,stop,j,g,lab,N,n1,n2);}}else if(g[i]){g[i]--;g[i+1]++;out.totals[4]++;GAP_CHANGED("diffusion",i,t,stop,j,g,lab,N,n1,n2);}}}t=stop;if(fold!=1.0&&t>=1800.0&&current_ka==ka){current_ka=ka*fold;next=t+clock();continue;}if(t>=next){double B=current_ka*(LATTICE-A1+1);double u=rng.u()*total_rate();int type=-1,j=-1,slot=-1;if(u<B){int slots=0;for(int i=0;i<=N;i++)slots+=max(0,g[i]-A1+1);if(rng.u()*(LATTICE-A1+1)<slots){slot=rng.pick(slots);for(j=0;j<=N;j++){int c=max(0,g[j]-A1+1);if(slot<c)break;slot-=c;}type=0;}}else if((u-=B)<kd*n1){int p=rng.pick(n1);for(j=0;j<N;j++)if(lab[j]==1&&p--==0)break;type=1;}else if((u-=kd*n1)<k12*n1){int p=rng.pick(n1);for(j=0;j<N;j++)if(lab[j]==1&&p--==0)break;if(g[j+1]>=10)type=2;}else if(n2){int p=rng.pick(n2);for(j=0;j<N;j++)if(lab[j]==2&&p--==0)break;type=3;}if(type>=0){if(type==0){int old=g[j];for(int z=N;z>j;z--)lab[z]=lab[z-1];for(int z=N+1;z>j+1;z--)g[z]=g[z-1];lab[j]=1;g[j]=slot;g[j+1]=old-A1-slot;n1++;N++;}if(type==1){g[j]+=A1+g[j+1];for(int z=j;z<N-1;z++)lab[z]=lab[z+1];for(int z=j+1;z<N;z++)g[z]=g[z+1];n1--;N--;}if(type==2){lab[j]=2;g[j+1]-=10;n1--;n2++;}if(type==3){lab[j]=1;g[j+1]+=10;n2--;n1++;}out.totals[type]++;GAP_CHANGED(type==0?"binding":type==1?"detachment":type==2?"expansion":"contraction",j,t,t,-1,g,lab,N,n1,n2);}next=t+clock();}}GAP_SNAPSHOT(ti*SNAP_DT,g,lab,N,n1,n2);int covered=A1*n1+A2*n2;assert(covered>=0&&covered<=LATTICE);int slots_now=0, eligible_now=0; for(int i=0;i<=N;i++) slots_now += max(0,g[i]-A1+1); for(int i=0;i<N;i++) if(lab[i]==1 && g[i+1]>=10) eligible_now++; out.snap.push_back(covered);out.snap.push_back(n1);out.snap.push_back(n2);out.snap.push_back(slots_now);out.snap.push_back(eligible_now);}
 return out;
}
int main(int argc,char**argv){assert(argc==8||argc==10||argc==11);double D=stod(argv[1]),k12=stod(argv[3]),k21=stod(argv[4]);double ka=argc>=10?stod(argv[8]):KA_VALUE,kd=argc>=10?stod(argv[9]):KD_VALUE,fold=argc==11?stod(argv[10]):1.0;int ic=stoi(argv[2]),rep=stoi(argv[5]);string stem=argv[6];uint64_t seed=stoull(argv[7]);vector<Result>all(rep);
 #pragma omp parallel for schedule(dynamic)
 for(int r=0;r<rep;r++)all[r]=simulate(D,ic,k12,k21,seed+r,ka,kd,fold);
 ofstream snap(stem+".bin",ios::binary);array<uint64_t,5>total{};for(auto&r:all){snap.write((char*)r.snap.data(),r.snap.size()*sizeof(int16_t));for(int i=0;i<5;i++)total[i]+=r.totals[i];}ofstream csv(stem+"_totals.csv");csv<<"binding,unbinding,expansion,contraction,diffusion\n";for(int i=0;i<5;i++)csv<<total[i]<<(i==4?'\n':',');cerr<<stem<<" DONE\n";}
