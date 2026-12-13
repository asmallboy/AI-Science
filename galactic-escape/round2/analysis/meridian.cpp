// Shooting in the meridional plane with L_z exactly zero. Internal time in kpc/(km/s).
#include <cmath>
#include <algorithm>
struct Result {double h,d,rv,v,tm,rad,drift;};
static double phi(double R,double z,int model){
  const double r=hypot(R,z),a=model==2?4.85:3.262,b=model==2?.305:.289;
  double bulge=model==2?17500./hypot(r,.184):43900./hypot(r,.236);
  double halo=model==2?6972500.*asinh(200./r)/200.:14220000.*log1p(r/45.02)/r;
  return -(bulge+halo+(model==2?282900.:309600.)/hypot(R,a+hypot(b,z)));
}
static Result trace(const double *p,double d,int model,int n,double rstop){
  const double x=p[9]+p[0]*d,y=p[10]+p[1]*d,z0=p[11]+p[2]*d;
  const double vx=p[6]+p[3]*d,vy=p[7]+p[4]*d,vz=p[8]+p[5]*d;
  const double rv=(y*vx-x*vy)/(x*p[1]-y*p[0]);
  double R=hypot(x,y),z=z0,U=(x*(vx+p[0]*rv)+y*(vy+p[1]*rv))/R,W=vz+p[2]*rv;
  double s=hypot(U,W),e0=phi(R,z,model)+.5*s*s;
  if(R*U+z*W<=0||s<110)return {NAN,d,rv,s,NAN,NAN,NAN};
  double dt=-hypot(R,z)/(s*n);
  double ar,az;
  auto accel=[&](){
    double q=R*R+z*z, r=sqrt(q),b=model==2?.305:.289, a=model==2?4.85:3.262;
    double w=sqrt(z*z+b*b),l=R*R+(a+w)*(a+w),den=q+(model==2?.184*.184:.236*.236);
    double disk=-(model==2?282900.:309600.)/(l*sqrt(l));
    double sph=-(model==2?17500.:43900.)/(den*sqrt(den));
    if(model==2)sph-=6972500./(q*sqrt(q+40000.));
    else sph-=14220000.*(log1p(r/45.02)-r/(r+45.02))/(q*r);
    ar=R*(sph+disk);az=z*(sph+disk*(1+a/w));
  };
  accel();
  for(int j=0;j<2*n;++j){
    double r0=R,zp=z,u0=U,w0=W;
    U+=.5*dt*ar; W+=.5*dt*az;
    R+=dt*U;z+=dt*W;accel();
    U+=.5*dt*ar; W+=.5*dt*az;
    if(R*R+z*z<=rstop*rstop || R*U+z*W<=0){
      double f=1.;
      if(R*R+z*z<=rstop*rstop){
        double a=hypot(r0,zp);f=(a-rstop)/(a-hypot(R,z));
      }else {double a=r0*u0+zp*w0;f=a/(a-R*U-z*W);}
      double residual=(1-f)*(r0*w0-zp*u0)+f*(R*W-z*U);
      double err=fabs(phi(R,z,model)+.5*(U*U+W*W)-e0)/std::max(220.*220.,fabs(e0));
      return {residual,d,rv,s,-dt*(j+f)/.001022712165045695,hypot(R,z),err};
    }
  }
  return {NAN,d,rv,s,NAN,NAN,NAN};
}
extern "C" void ray(int count,const double* p,double* out,double seed,int model,int n,double rstop){
  for(int i=0;i<count;++i,p+=12,out+=7){
    Result a=trace(p,.992*seed,model,n,rstop),b=trace(p,1.008*seed,model,n,rstop);
    for(int t=0;t<10;++t){
      if(!std::isfinite(b.h)||!std::isfinite(a.h)||fabs(b.h)<1.e-7)break;
      double d=b.d-b.h*(b.d-a.d)/(b.h-a.h);
      if(d<.2||d>35||!std::isfinite(d))break;
      a=b;b=trace(p,d,model,n,rstop);
    }
    out[0]=b.d;out[1]=b.rv;out[2]=b.v;out[3]=b.tm;out[4]=b.h;out[5]=b.rad;out[6]=b.drift;
  }
}

// Search for a sign change of meridional angular momentum inside the supplied
// distance range; small unresolved intervals and tangencies can be missed.
extern "C" void envelope(int count,const double* p,double* out,int nd,const double *ds,int n){
  for(int i=0;i<count;++i,p+=12,out+=4){
    out[0]=out[1]=out[2]=out[3]=NAN;
    Result a=trace(p,ds[0],2,n,.1);
    for(int j=1;j<nd;++j){
      Result b=trace(p,ds[j],2,n,.1);
      if(std::isfinite(a.h)&&std::isfinite(b.h)&&a.h*b.h<=0&&std::min(fabs(a.rv),fabs(b.rv))<1700.){
        Result lo=a,hi=b;
        for(int t=0;t<23;++t){
          Result mid=trace(p,(lo.d+hi.d)/2.,2,n,.1);
          if(!std::isfinite(mid.h))break;
          if(mid.h*lo.h<=0)hi=mid;
          else lo=mid;
        }
        Result root=fabs(lo.h)<fabs(hi.h)?lo:hi;
        if(std::isfinite(root.h)&&fabs(root.h)<.01&&root.rad<.101&&fabs(root.rv)<=1200.&&root.tm<=50){
          out[0]=root.d;out[1]=root.rv;out[2]=root.v;out[3]=root.tm;break;
        }
      }
      a=b;
    }
  }
}
