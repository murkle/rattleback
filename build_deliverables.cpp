#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <queue>
#include <sstream>
#include <string>
#include <vector>

struct Vec3 {
    double x=0,y=0,z=0;
    Vec3()=default; Vec3(double x_,double y_,double z_):x(x_),y(y_),z(z_){}
    Vec3 operator+(const Vec3& o)const{return{x+o.x,y+o.y,z+o.z};}
    Vec3 operator-(const Vec3& o)const{return{x-o.x,y-o.y,z-o.z};}
    Vec3 operator-()const{return{-x,-y,-z};}
    Vec3 operator*(double s)const{return{x*s,y*s,z*s};}
    Vec3 operator/(double s)const{return{x/s,y/s,z/s};}
    Vec3& operator+=(const Vec3& o){x+=o.x;y+=o.y;z+=o.z;return*this;}
    double dot(const Vec3& o)const{return x*o.x+y*o.y+z*o.z;}
    Vec3 cross(const Vec3& o)const{return{y*o.z-z*o.y,z*o.x-x*o.z,x*o.y-y*o.x};}
    double norm2()const{return dot(*this);}
    double norm()const{return std::sqrt(norm2());}
    Vec3 normalized()const{double n=norm();return n>0?(*this)/n:Vec3{0,0,0};}
};
struct Mat3 {
    double m[3][3]={{0}};
    static Mat3 identity(){Mat3 r;r.m[0][0]=r.m[1][1]=r.m[2][2]=1;return r;}
    Vec3 operator*(const Vec3& v)const{return{m[0][0]*v.x+m[0][1]*v.y+m[0][2]*v.z,m[1][0]*v.x+m[1][1]*v.y+m[1][2]*v.z,m[2][0]*v.x+m[2][1]*v.y+m[2][2]*v.z};}
    Mat3 operator*(const Mat3& o)const{Mat3 r;for(int i=0;i<3;++i)for(int j=0;j<3;++j)for(int k=0;k<3;++k)r.m[i][j]+=m[i][k]*o.m[k][j];return r;}
    Mat3 transpose()const{Mat3 r;for(int i=0;i<3;++i)for(int j=0;j<3;++j)r.m[i][j]=m[j][i];return r;}
    Mat3 inverse()const{
        double a=m[0][0],b=m[0][1],c=m[0][2],d=m[1][0],e=m[1][1],f=m[1][2],g=m[2][0],h=m[2][1],i=m[2][2];
        double A=e*i-f*h,B=-(d*i-f*g),C=d*h-e*g,D=-(b*i-c*h),E=a*i-c*g,F=-(a*h-b*g),G=b*f-c*e,H=-(a*f-c*d),I=a*e-b*d;
        double id=1.0/(a*A+b*B+c*C); Mat3 inv;
        inv.m[0][0]=A*id;inv.m[0][1]=D*id;inv.m[0][2]=G*id;inv.m[1][0]=B*id;inv.m[1][1]=E*id;inv.m[1][2]=H*id;inv.m[2][0]=C*id;inv.m[2][1]=F*id;inv.m[2][2]=I*id;
        return inv;
    }
};
struct Quat {
    double w=1,x=0,y=0,z=0;
    Quat normalized()const{double n=std::sqrt(w*w+x*x+y*y+z*z);return{w/n,x/n,y/n,z/n};}
    Mat3 toMat3()const{
        Mat3 R; double xx=x*x,yy=y*y,zz=z*z,xy=x*y,xz=x*z,yz=y*z,wx=w*x,wy=w*y,wz=w*z;
        R.m[0][0]=1-2*(yy+zz);R.m[0][1]=2*(xy-wz);R.m[0][2]=2*(xz+wy);
        R.m[1][0]=2*(xy+wz);R.m[1][1]=1-2*(xx+zz);R.m[1][2]=2*(yz-wx);
        R.m[2][0]=2*(xz-wy);R.m[2][1]=2*(yz+wx);R.m[2][2]=1-2*(xx+yy);
        return R;
    }
    static Quat fromAxisAngle(Vec3 axis,double angle){Vec3 a=axis.normalized();double s=std::sin(0.5*angle);return{std::cos(0.5*angle),a.x*s,a.y*s,a.z*s};}
};

struct ShapeConfig {
    std::string name;
    double H=0.016, rx_bot=0.360, ry_bot=0.017, bot_skew_deg=0.0;
    double rx_top=0.330, ry_top=0.023, top_skew_deg=-11.0;
    double b_clip=0.0125, x_clip_frac=0.90, density=1240.0;
};

void getQuadMatrices(const ShapeConfig& cfg, double Qb[2][2], double Qt[2][2]) {
    auto makeQ=[](double rx,double ry,double deg,double Q[2][2]){
        double th=deg*M_PI/180.0, c=std::cos(th), s=std::sin(th), kx=1.0/rx, ky=1.0/ry;
        Q[0][0]=c*c*kx+s*s*ky; Q[0][1]=Q[1][0]=c*s*(kx-ky); Q[1][1]=s*s*kx+c*c*ky;
    };
    makeQ(cfg.rx_bot, cfg.ry_bot, cfg.bot_skew_deg, Qb);
    makeQ(cfg.rx_top, cfg.ry_top, cfg.top_skew_deg, Qt);
}
inline double evalBot(const double Qb[2][2], double x, double y, double* gx=nullptr, double* gy=nullptr){
    if(gx)*gx=Qb[0][0]*x+Qb[0][1]*y; if(gy)*gy=Qb[1][0]*x+Qb[1][1]*y;
    return 0.5*(Qb[0][0]*x*x+2*Qb[0][1]*x*y+Qb[1][1]*y*y);
}
inline double evalTop(const ShapeConfig& cfg, const double Qt[2][2], double x, double y){
    return cfg.H - 0.5*(Qt[0][0]*x*x+2*Qt[0][1]*x*y+Qt[1][1]*y*y);
}

struct ModelMesh {
    std::vector<Vec3> verts; std::vector<std::array<int,3>> tris;
    double volume=0,mass=0,len_mm=0,wid_mm=0,hgt_mm=0; Vec3 com; Mat3 inertia_G;
};

void computeMassProperties(ModelMesh& mesh, double density) {
    double vol=0; Vec3 com_num{0,0,0}, bmin{1e9,1e9,1e9}, bmax{-1e9,-1e9,-1e9};
    for(const auto& v:mesh.verts){
        bmin.x=std::min(bmin.x,v.x);bmax.x=std::max(bmax.x,v.x);
        bmin.y=std::min(bmin.y,v.y);bmax.y=std::max(bmax.y,v.y);
        bmin.z=std::min(bmin.z,v.z);bmax.z=std::max(bmax.z,v.z);
    }
    mesh.len_mm=(bmax.x-bmin.x)*1000; mesh.wid_mm=(bmax.y-bmin.y)*1000; mesh.hgt_mm=(bmax.z-bmin.z)*1000;
    for(const auto& t:mesh.tris){
        const Vec3& a=mesh.verts[t[0]], &b=mesh.verts[t[1]], &c=mesh.verts[t[2]];
        double v6=a.dot(b.cross(c)); vol+=v6/6.0; com_num+=(a+b+c)*(v6/24.0);
    }
    mesh.volume=vol; mesh.mass=vol*density; mesh.com=com_num/vol;
    double C[3][3]={{0}};
    for(const auto& t:mesh.tris){
        Vec3 p=mesh.verts[t[0]]-mesh.com, q=mesh.verts[t[1]]-mesh.com, r=mesh.verts[t[2]]-mesh.com;
        double vt=p.dot(q.cross(r))/6.0, pv[3]={p.x,p.y,p.z}, qv[3]={q.x,q.y,q.z}, rv[3]={r.x,r.y,r.z};
        for(int j=0;j<3;++j)for(int k=0;k<3;++k)
            C[j][k]+=(vt/20.0)*(2*(pv[j]*pv[k]+qv[j]*qv[k]+rv[j]*rv[k])+pv[j]*qv[k]+qv[j]*pv[k]+pv[j]*rv[k]+rv[j]*pv[k]+qv[j]*rv[k]+rv[j]*qv[k]);
    }
    double tr=C[0][0]+C[1][1]+C[2][2];
    for(int j=0;j<3;++j)for(int k=0;k<3;++k) mesh.inertia_G.m[j][k]=density*((j==k?tr:0.0)-C[j][k]);
}

struct TopologyAudit {
    bool watertight = false;
    int V=0, E=0, F=0, euler_chi=0, components=0, open_edges=0, nonmanifold_edges=0;
};

TopologyAudit auditTopology(const ModelMesh& mesh) {
    TopologyAudit ta;
    ta.V = (int)mesh.verts.size();
    ta.F = (int)mesh.tris.size();
    std::vector<std::pair<int64_t, int>> edges;
    edges.reserve(mesh.tris.size()*3);
    std::vector<std::vector<int>> adj(ta.V);
    for(const auto& t:mesh.tris){
        for(int k=0;k<3;++k){
            int u=t[k], v=t[(k+1)%3];
            edges.push_back({(int64_t(std::min(u,v))<<32)|uint32_t(std::max(u,v)), (u<v)?1:-1});
            adj[u].push_back(v); adj[v].push_back(u);
        }
    }
    std::sort(edges.begin(), edges.end(), [](auto& a, auto& b){ return a.first < b.first; });
    size_t i=0;
    while(i<edges.size()){
        size_t j=i; int sum=0, cnt=0;
        while(j<edges.size() && edges[j].first==edges[i].first){ sum+=edges[j].second; cnt++; j++; }
        ta.E++;
        if(cnt!=2 || sum!=0){ if(cnt==1) ta.open_edges++; else ta.nonmanifold_edges++; }
        i=j;
    }
    ta.watertight = (ta.open_edges==0 && ta.nonmanifold_edges==0);
    ta.euler_chi = ta.V - ta.E + ta.F;
    std::vector<bool> vis(ta.V, false);
    for(int s=0;s<ta.V;++s){
        if(vis[s]) continue;
        ta.components++;
        std::queue<int> q; q.push(s); vis[s]=true;
        while(!q.empty()){
            int u=q.front(); q.pop();
            for(int v:adj[u]) if(!vis[v]){ vis[v]=true; q.push(v); }
        }
    }
    return ta;
}

ModelMesh buildMesh(const ShapeConfig& cfg, int n_ang=360, int n_rad=64) {
    double Qb[2][2], Qt[2][2], Qs[2][2];
    getQuadMatrices(cfg, Qb, Qt);
    for(int i=0;i<2;++i)for(int j=0;j<2;++j) Qs[i][j]=Qb[i][j]+Qt[i][j];
    double x_y0_max = std::sqrt(2.0 * cfg.H / Qs[0][0]);
    double x_clip = cfg.x_clip_frac * x_y0_max;

    std::vector<double> th_arr;
    for(int ia=0;ia<n_ang;++ia) th_arr.push_back(2.0*M_PI*ia/n_ang);
    for(double y_c : {-cfg.b_clip, cfg.b_clip}){
        double A=0.5*Qs[0][0], B=Qs[0][1]*y_c, C=0.5*Qs[1][1]*y_c*y_c-cfg.H, disc=B*B-4*A*C;
        if(disc>0){ double sd=std::sqrt(disc); for(double xr:{(-B-sd)/(2*A),(-B+sd)/(2*A)}) if(std::abs(xr)<=x_clip){ double th=std::atan2(y_c,xr); if(th<0)th+=2*M_PI; th_arr.push_back(th); } }
    }
    for(double x_c : {-x_clip, x_clip}){
        double A=0.5*Qs[1][1], B=Qs[0][1]*x_c, C=0.5*Qs[0][0]*x_c*x_c-cfg.H, disc=B*B-4*A*C;
        if(disc>0){ double sd=std::sqrt(disc); for(double yr:{(-B-sd)/(2*A),(-B+sd)/(2*A)}) if(std::abs(yr)<=cfg.b_clip){ double th=std::atan2(yr,x_c); if(th<0)th+=2*M_PI; th_arr.push_back(th); } }
    }
    for(double x_c : {-x_clip, x_clip}){
        for(double y_c : {-cfg.b_clip, cfg.b_clip}){
            double th=std::atan2(y_c, x_c); if(th<0)th+=2*M_PI; th_arr.push_back(th);
        }
    }
    std::sort(th_arr.begin(), th_arr.end());
    std::vector<double> th_uniq;
    for(double th:th_arr) if(th_uniq.empty()||th-th_uniq.back()>1e-5) th_uniq.push_back(th);
    if(th_uniq.size()>2 && (2*M_PI-th_uniq.back()+th_uniq.front())<1e-5) th_uniq.pop_back();
    n_ang=(int)th_uniq.size();

    std::vector<double> rmax_arr(n_ang);
    for(int ia=0;ia<n_ang;++ia){
        double cth=std::cos(th_uniq[ia]), sth=std::sin(th_uniq[ia]);
        double qd=0.5*(Qs[0][0]*cth*cth+2*Qs[0][1]*cth*sth+Qs[1][1]*sth*sth);
        double r=std::sqrt(cfg.H/qd);
        if(std::abs(sth)>1e-12) r=std::min(r, cfg.b_clip/std::abs(sth));
        if(std::abs(cth)>1e-12) r=std::min(r, x_clip/std::abs(cth));
        rmax_arr[ia]=r;
    }
    ModelMesh mesh;
    int bot_center=0; mesh.verts.push_back({0,0,evalBot(Qb,0,0)}); int bot_ring_start=1;
    for(int ir=1;ir<=n_rad;++ir){
        double s=double(ir)/n_rad;
        for(int ia=0;ia<n_ang;++ia){ double rad=s*rmax_arr[ia], x=rad*std::cos(th_uniq[ia]), y=rad*std::sin(th_uniq[ia]); mesh.verts.push_back({x,y,evalBot(Qb,x,y)}); }
    }
    int top_center=(int)mesh.verts.size(); mesh.verts.push_back({0,0,evalTop(cfg,Qt,0,0)}); int top_ring_start=(int)mesh.verts.size();
    for(int ir=1;ir<=n_rad;++ir){
        double s=double(ir)/n_rad;
        for(int ia=0;ia<n_ang;++ia){
            double rad=s*rmax_arr[ia], x=rad*std::cos(th_uniq[ia]), y=rad*std::sin(th_uniq[ia]);
            double zb=evalBot(Qb,x,y), zt=evalTop(cfg,Qt,x,y);
            if(ir==n_rad && std::abs(zt-zb)<1e-6) continue;
            mesh.verts.push_back({x,y,zt});
        }
    }
    // Rebuild cleanly with explicit index map so there are ZERO unused vertices in top_ring_start!
    mesh.verts.resize(top_ring_start);
    std::vector<int> top_ring_idx(n_rad * n_ang, -1);
    auto b_idx=[&](int ir,int ia){return bot_ring_start+(ir-1)*n_ang+(ia%n_ang);};
    for(int ir=1;ir<=n_rad;++ir){
        double s=double(ir)/n_rad;
        for(int ia=0;ia<n_ang;++ia){
            double rad=s*rmax_arr[ia], x=rad*std::cos(th_uniq[ia]), y=rad*std::sin(th_uniq[ia]);
            double zb=evalBot(Qb,x,y), zt=evalTop(cfg,Qt,x,y);
            int bi = b_idx(n_rad, ia);
            if(ir==n_rad && std::abs(zt-zb)<1e-6){
                top_ring_idx[(ir-1)*n_ang+ia] = bi;
            } else {
                top_ring_idx[(ir-1)*n_ang+ia] = (int)mesh.verts.size();
                mesh.verts.push_back({x,y,zt});
            }
        }
    }
    auto t_idx=[&](int ir,int ia){ return top_ring_idx[(ir-1)*n_ang+(ia%n_ang)]; };

    for(int ia=0;ia<n_ang;++ia){ int ia2=(ia+1)%n_ang; mesh.tris.push_back({bot_center,b_idx(1,ia2),b_idx(1,ia)}); mesh.tris.push_back({top_center,t_idx(1,ia),t_idx(1,ia2)}); }
    for(int ir=1;ir<n_rad;++ir)for(int ia=0;ia<n_ang;++ia){
        int ia2=(ia+1)%n_ang;
        int ba=b_idx(ir,ia),bb=b_idx(ir,ia2),bc=b_idx(ir+1,ia2),bd=b_idx(ir+1,ia); mesh.tris.push_back({ba,bb,bc}); mesh.tris.push_back({ba,bc,bd});
        int ta=t_idx(ir,ia),tb=t_idx(ir,ia2),tc=t_idx(ir+1,ia2),td=t_idx(ir+1,ia); mesh.tris.push_back({ta,tc,tb}); mesh.tris.push_back({ta,td,tc});
    }
    for(int ia=0;ia<n_ang;++ia){
        int ia2=(ia+1)%n_ang; int b1=b_idx(n_rad,ia),b2=b_idx(n_rad,ia2),t1=t_idx(n_rad,ia),t2=t_idx(n_rad,ia2);
        if(b1==t1 && b2==t2) continue;
        if(b1!=t1 && b2!=t2){ mesh.tris.push_back({b1,b2,t2}); mesh.tris.push_back({b1,t2,t1}); }
        else if(b1==t1) mesh.tris.push_back({b1,b2,t2}); else mesh.tris.push_back({b1,b2,t1});
    }
    computeMassProperties(mesh, cfg.density);
    return mesh;
}

struct RattlebackPhysics {
    Vec3 P0_body; double a=0,theta=0,phi=0,xi_deg=0,alpha=0,beta=0,gamma=0,mu_bondi=0,kappa_bondi=0,omega_p=0,omega_r=0,Kp=0,Kr=0,eq_tilt_deg=0,max_ovh_deg=0,bed_area_mm2=0,tip_thick_mm=0;
};

RattlebackPhysics analyzeDesign(const ShapeConfig& cfg, const ModelMesh& mesh) {
    RattlebackPhysics res; double Qb[2][2], Qt[2][2]; getQuadMatrices(cfg, Qb, Qt);
    double x=0,y=0;
    for(int it=0;it<40;++it){
        double gx,gy,zb=evalBot(Qb,x,y,&gx,&gy); Vec3 d=Vec3{x,y,zb}-mesh.com;
        double fx=d.x+d.z*gx, fy=d.y+d.z*gy; if(fx*fx+fy*fy<1e-24) break;
        double Hxx=1+gx*gx+d.z*Qb[0][0], Hxy=gx*gy+d.z*Qb[0][1], Hyy=1+gy*gy+d.z*Qb[1][1], det=Hxx*Hyy-Hxy*Hxy;
        x-=(Hyy*fx-Hxy*fy)/det; y-=(-Hxy*fx+Hxx*fy)/det;
    }
    double gx,gy,zb0=evalBot(Qb,x,y,&gx,&gy); res.P0_body={x,y,zb0};
    Vec3 up_eq=(mesh.com-res.P0_body).normalized(); res.a=(mesh.com-res.P0_body).norm();
    res.eq_tilt_deg=std::acos(std::clamp(up_eq.z,-1.0,1.0))*180.0/M_PI;
    Vec3 z_eq=-up_eq, x_eq=(Vec3{1,0,0}-z_eq*z_eq.x).normalized(), y_eq=z_eq.cross(x_eq);
    Mat3 R_eq; R_eq.m[0][0]=x_eq.x;R_eq.m[0][1]=y_eq.x;R_eq.m[0][2]=z_eq.x; R_eq.m[1][0]=x_eq.y;R_eq.m[1][1]=y_eq.y;R_eq.m[1][2]=z_eq.y; R_eq.m[2][0]=x_eq.z;R_eq.m[2][1]=y_eq.z;R_eq.m[2][2]=z_eq.z;
    Mat3 I_eq=R_eq.transpose()*mesh.inertia_G*R_eq;
    double Ixx=I_eq.m[0][0], Iyy=I_eq.m[1][1], Ixy=I_eq.m[0][1], phi_I=0.5*std::atan2(2*Ixy,Ixx-Iyy);
    double cI=std::cos(phi_I),sI=std::sin(phi_I),I1=cI*cI*Ixx+2*cI*sI*Ixy+sI*sI*Iyy,I2=sI*sI*Ixx-2*cI*sI*Ixy+cI*cI*Iyy;
    if(I1<I2){phi_I+=0.5*M_PI;std::swap(I1,I2);}
    res.alpha=I1/(mesh.mass*res.a*res.a)+1; res.beta=I2/(mesh.mass*res.a*res.a)+1; res.gamma=I_eq.m[2][2]/(mesh.mass*res.a*res.a);
    double denom=std::sqrt(1+gx*gx+gy*gy);
    auto qv=[&](double ax,double ay,double bx,double by){return(ax*(Qb[0][0]*bx+Qb[0][1]*by)+ay*(Qb[1][0]*bx+Qb[1][1]*by))/denom;};
    double K11=qv(x_eq.x,x_eq.y,x_eq.x,x_eq.y),K12=qv(x_eq.x,x_eq.y,y_eq.x,y_eq.y),K22=qv(y_eq.x,y_eq.y,y_eq.x,y_eq.y);
    double phi_K=0.5*std::atan2(2*K12,K11-K22), cK=std::cos(phi_K), sK=std::sin(phi_K);
    double kap1=cK*cK*K11+2*cK*sK*K12+sK*sK*K22, kap2=sK*sK*K11-2*cK*sK*K12+cK*cK*K22;
    if(kap1<kap2){phi_K+=0.5*M_PI;std::swap(kap1,kap2);}
    res.theta=res.a*kap1; res.phi=res.a*kap2;
    double dphi=phi_K-phi_I; while(dphi>0.5*M_PI)dphi-=M_PI; while(dphi<-0.5*M_PI)dphi+=M_PI;
    res.xi_deg=dphi*180/M_PI;
    double xi=dphi,g=9.81,psi=std::cos(2*xi),db=res.alpha*res.beta*res.theta*res.phi;
    res.mu_bondi=(2-(res.theta+res.phi)-(res.alpha+res.beta-res.gamma)*(res.theta+res.phi-2*res.theta*res.phi))/db;
    res.kappa_bondi=(1-0.5*(res.alpha+res.beta-2*res.gamma)*(res.theta+res.phi)+(res.alpha-res.gamma)*(res.beta-res.gamma)*res.theta*res.phi-0.5*(res.alpha-res.beta)*(res.theta-res.phi)*psi)/db;
    double th_r=xi+0.5*M_PI,cr=std::cos(th_r),sr=std::sin(th_r);
    double g11=cr*cr/res.theta+sr*sr/res.phi,g12=cr*sr*(1/res.theta-1/res.phi),g22=sr*sr/res.theta+cr*cr/res.phi;
    double H11=(g/res.a)*(g11-1)/res.alpha,H12=(g/res.a)*g12/std::sqrt(res.alpha*res.beta),H22=(g/res.a)*(g22-1)/res.beta;
    double disc=std::sqrt((H11-H22)*(H11-H22)+4*H12*H12),wp2=0.5*(H11+H22+disc),wr2=0.5*(H11+H22-disc);
    res.omega_p=std::sqrt(std::max(0.0,wp2)); res.omega_r=std::sqrt(std::max(0.0,wr2));
    double fac=0.5*std::abs(std::sin(2*xi))*(1/res.beta-1/res.alpha)*(1/res.phi-1/res.theta);
    res.Kp=fac*wp2/std::max(1e-12,wp2-wr2); res.Kr=fac*wr2/std::max(1e-12,wp2-wr2);

    double max_ovh=0,bed_area=0,min_y=1e9;
    for(const auto& v:mesh.verts) min_y=std::min(min_y,v.y);
    for(const auto& t:mesh.tris){
        const Vec3& A=mesh.verts[t[0]],&B=mesh.verts[t[1]],&C=mesh.verts[t[2]];
        Vec3 cross=(B-A).cross(C-A); double area2=cross.norm(); if(area2<1e-16) continue;
        Vec3 n=cross/area2;
        if(std::abs(A.y-min_y)<1e-6&&std::abs(B.y-min_y)<1e-6&&std::abs(C.y-min_y)<1e-6&&n.y<-0.99){ bed_area+=0.5*area2*1e6; continue; }
        if(n.y<-1e-6){ double horiz=std::sqrt(n.x*n.x+n.z*n.z); max_ovh=std::max(max_ovh,std::atan2(-n.y,horiz)*180.0/M_PI); }
    }
    res.max_ovh_deg=max_ovh; res.bed_area_mm2=bed_area;
    double x_y0_max=std::sqrt(2.0*cfg.H/(Qb[0][0]+Qt[0][0]));
    double xt=cfg.x_clip_frac*x_y0_max;
    res.tip_thick_mm=(evalTop(cfg,Qt,xt,0)-evalBot(Qb,xt,0))*1000.0;
    return res;
}

bool solve3x3(double A[3][3],const double b[3],double x[3]){
    double M[3][4]; for(int i=0;i<3;++i){for(int j=0;j<3;++j)M[i][j]=A[i][j];M[i][3]=b[i];}
    for(int col=0;col<3;++col){
        int piv=col;for(int r=col+1;r<3;++r)if(std::abs(M[r][col])>std::abs(M[piv][col]))piv=r;
        if(std::abs(M[piv][col])<1e-18)return false;
        if(piv!=col)for(int c=col;c<4;++c)std::swap(M[col][c],M[piv][c]);
        double d=M[col][col];for(int r=col+1;r<3;++r){double f=M[r][col]/d;for(int c=col;c<4;++c)M[r][c]-=f*M[col][c];}
    }
    for(int i=2;i>=0;--i){double s=M[i][3];for(int j=i+1;j<3;++j)s-=M[i][j]*x[j];x[i]=s/M[i][i];}
    return true;
}

struct SimParams { double mu_s=0.25,mu_k=0.20,patch_radius=0.00035,roll_res=0.00004,dt=0.0002,t_end=7.0; };
struct SimResult { double t_reversal=-1,n_peak_rev=0,total_rev_deg=0,max_pitch_deg=0,max_roll_deg=0,late_roll_deg=0,end_spin=0; };

SimResult runSimulation(const ShapeConfig& cfg,const ModelMesh& mesh,const RattlebackPhysics& phys,
                        double init_spin,double init_pitch_deg,double init_roll_deg,const SimParams& sp,
                        const std::string& csv_path="") {
    double Qb[2][2],Qt[2][2]; getQuadMatrices(cfg,Qb,Qt);
    double det=Qb[0][0]*Qb[1][1]-Qb[0][1]*Qb[1][0];
    double invQb[2][2]={{Qb[1][1]/det,-Qb[0][1]/det},{-Qb[1][0]/det,Qb[0][0]/det}};
    double M=mesh.mass,g=9.81; Mat3 I_body=mesh.inertia_G,I_body_inv=I_body.inverse();
    Vec3 z_eq=-(mesh.com-phys.P0_body).normalized(), x_eq=(Vec3{1,0,0}-z_eq*z_eq.x).normalized(), y_eq=z_eq.cross(x_eq);
    Mat3 R0; R0.m[0][0]=x_eq.x;R0.m[0][1]=x_eq.y;R0.m[0][2]=x_eq.z; R0.m[1][0]=-y_eq.x;R0.m[1][1]=-y_eq.y;R0.m[1][2]=-y_eq.z; R0.m[2][0]=-z_eq.x;R0.m[2][1]=-z_eq.y;R0.m[2][2]=-z_eq.z;
    auto matToQuat=[](const Mat3& R)->Quat{
        double tr=R.m[0][0]+R.m[1][1]+R.m[2][2];Quat q;
        if(tr>0){double s=std::sqrt(tr+1)*2;q={0.25*s,(R.m[2][1]-R.m[1][2])/s,(R.m[0][2]-R.m[2][0])/s,(R.m[1][0]-R.m[0][1])/s};}
        else if(R.m[0][0]>R.m[1][1]&&R.m[0][0]>R.m[2][2]){double s=std::sqrt(1+R.m[0][0]-R.m[1][1]-R.m[2][2])*2;q={(R.m[2][1]-R.m[1][2])/s,0.25*s,(R.m[0][1]+R.m[1][0])/s,(R.m[0][2]+R.m[2][0])/s};}
        else if(R.m[1][1]>R.m[2][2]){double s=std::sqrt(1+R.m[1][1]-R.m[0][0]-R.m[2][2])*2;q={(R.m[0][2]-R.m[2][0])/s,(R.m[0][1]+R.m[1][0])/s,0.25*s,(R.m[1][2]+R.m[2][1])/s};}
        else{double s=std::sqrt(1+R.m[2][2]-R.m[0][0]-R.m[1][1])*2;q={(R.m[1][0]-R.m[0][1])/s,(R.m[0][2]+R.m[2][0])/s,(R.m[1][2]+R.m[2][1])/s,0.25*s};}
        return q.normalized();
    };
    auto mulQ=[](const Quat& a,const Quat& b)->Quat{return{a.w*b.w-a.x*b.x-a.y*b.y-a.z*b.z,a.w*b.x+a.x*b.w+a.y*b.z-a.z*b.y,a.w*b.y-a.x*b.z+a.y*b.w+a.z*b.x,a.w*b.z+a.x*b.y-a.y*b.x+a.z*b.w};};
    Quat q=matToQuat(R0);
    q=mulQ(Quat::fromAxisAngle({0,1,0},init_pitch_deg*M_PI/180),q);
    q=mulQ(Quat::fromAxisAngle({1,0,0},init_roll_deg*M_PI/180),q).normalized();
    auto contactInBody=[&](const Vec3& u_b,double& cx,double& cy,double& cz){
        double rx=-u_b.x/u_b.z,ry=-u_b.y/u_b.z;cx=invQb[0][0]*rx+invQb[0][1]*ry;cy=invQb[1][0]*rx+invQb[1][1]*ry;cz=evalBot(Qb,cx,cy);
    };
    Vec3 w_world{0,0,init_spin}; Mat3 Ri=q.toMat3(); Vec3 ub0=Ri.transpose()*Vec3{0,0,1};
    double cx0,cy0,cz0; contactInBody(ub0,cx0,cy0,cz0); Vec3 v_G=-w_world.cross(Ri*(Vec3{cx0,cy0,cz0}-mesh.com));
    struct State{Quat q;Vec3 w_w,v_G;}; struct Deriv{Quat dq;Vec3 dw_w,dv_G;};
    auto evalDeriv=[&](const State& st)->Deriv{
        Quat qn=st.q.normalized(); Mat3 R=qn.toMat3(),Rt=R.transpose(); Vec3 u_b=Rt*Vec3{0,0,1};
        double cx,cy,cz; contactInBody(u_b,cx,cy,cz); Vec3 r_w=R*(Vec3{cx,cy,cz}-mesh.com);
        Vec3 du_b=u_b.cross(Rt*st.w_w);
        double drx=-(du_b.x*u_b.z-u_b.x*du_b.z)/(u_b.z*u_b.z), dry=-(du_b.y*u_b.z-u_b.y*du_b.z)/(u_b.z*u_b.z);
        double dcx=invQb[0][0]*drx+invQb[0][1]*dry, dcy=invQb[1][0]*drx+invQb[1][1]*dry;
        double dcz=(Qb[0][0]*cx+Qb[0][1]*cy)*dcx+(Qb[1][0]*cx+Qb[1][1]*cy)*dcy;
        Vec3 dr_w=R*Vec3{dcx,dcy,dcz}; Mat3 Iw=R*I_body*Rt,Iw_inv=R*I_body_inv*Rt; Vec3 gyro=st.w_w.cross(Iw*st.w_w);
        auto getPatchTorque=[&](double Nv)->Vec3{
            Vec3 tau{0,0,0}; double Np=std::max(0.0,Nv);
            tau.z=-(2.0/3.0)*sp.mu_k*Np*sp.patch_radius*std::tanh(st.w_w.z/0.15);
            double wxy=std::sqrt(st.w_w.x*st.w_w.x+st.w_w.y*st.w_w.y);
            if(wxy>1e-9){double sr=std::tanh(wxy/0.15);tau.x=-sp.roll_res*Np*sr*(st.w_w.x/wxy);tau.y=-sp.roll_res*Np*sr*(st.w_w.y/wxy);}
            return tau;
        };
        Mat3 Rx; Rx.m[0][1]=-r_w.z;Rx.m[0][2]=r_w.y;Rx.m[1][0]=r_w.z;Rx.m[1][2]=-r_w.x;Rx.m[2][0]=-r_w.y;Rx.m[2][1]=r_w.x;
        Mat3 Kf=Rx*Iw_inv*Rx, A_mat; for(int i=0;i<3;++i)for(int j=0;j<3;++j)A_mat.m[i][j]=(i==j?1.0/M:0.0)-Kf.m[i][j];
        Vec3 v_slip=st.v_G+st.w_w.cross(r_w); double vsxy=std::sqrt(v_slip.x*v_slip.x+v_slip.y*v_slip.y);
        Vec3 kin_bias=Vec3{0,0,-g}+st.w_w.cross(st.w_w.cross(r_w)+dr_w); Vec3 F{0,0,M*g};
        for(int pass=0;pass<2;++pass){
            Vec3 tau_p=getPatchTorque(F.z), b_vec=-(kin_bias-Rx*(Iw_inv*(tau_p-gyro))); bool try_stick=(vsxy<1e-4);
            if(try_stick){
                double A3[3][3],b3[3],f3[3]; for(int i=0;i<3;++i){b3[i]=(&b_vec.x)[i];for(int j=0;j<3;++j)A3[i][j]=A_mat.m[i][j];}
                solve3x3(A3,b3,f3); F={f3[0],f3[1],f3[2]}; if(F.z>0&&std::sqrt(F.x*F.x+F.y*F.y)>sp.mu_s*F.z)try_stick=false;
            }
            if(!try_stick){
                Vec3 dir=(vsxy>=1e-6)?Vec3{-v_slip.x/vsxy,-v_slip.y/vsxy,0}:Vec3{0,0,0};
                double dn=A_mat.m[2][0]*sp.mu_k*dir.x+A_mat.m[2][1]*sp.mu_k*dir.y+A_mat.m[2][2], Nv=b_vec.z/dn;
                F={sp.mu_k*dir.x*Nv, sp.mu_k*dir.y*Nv, Nv};
            }
        }
        Vec3 tau_p=getPatchTorque(F.z), dw_w=Iw_inv*(r_w.cross(F)+tau_p-gyro), dv_G=F/M-Vec3{0,0,g};
        Quat dq=mulQ({0,st.w_w.x,st.w_w.y,st.w_w.z},qn); dq.w*=0.5;dq.x*=0.5;dq.y*=0.5;dq.z*=0.5;
        return{dq,dw_w,dv_G};
    };
    State st{q,w_world,v_G}; SimResult res; double yaw=0,yaw_rev=0,dt=sp.dt; int steps=(int)(sp.t_end/dt);
    int se=std::max(1,(int)(0.01/dt));
    std::ofstream csv;
    if(!csv_path.empty()){ csv.open(csv_path); csv << "t_s,spin_rad_s,yaw_deg,pitch_deg,roll_deg\n"; }
    for(int step=0;step<=steps;++step){
        double t=step*dt,spin=st.w_w.z; yaw+=spin*dt;
        Mat3 R=st.q.normalized().toMat3();
        double pitch=std::asin(std::clamp((R*x_eq).z,-1.0,1.0))*180/M_PI;
        double roll=std::asin(std::clamp((R*y_eq).z,-1.0,1.0))*180/M_PI;
        res.max_pitch_deg=std::max(res.max_pitch_deg,std::abs(pitch));
        res.max_roll_deg=std::max(res.max_roll_deg,std::abs(roll));
        if(t>=3.0) res.late_roll_deg=std::max(res.late_roll_deg,std::abs(roll));
        if(csv.is_open() && step%se==0) csv << t << "," << spin << "," << yaw*180/M_PI << "," << pitch << "," << roll << "\n";
        if(res.t_reversal<0 && step>5 && ((init_spin>0&&spin<=0)||(init_spin<0&&spin>=0))){res.t_reversal=t;yaw_rev=yaw;}
        if(res.t_reversal>=0){
            if(init_spin>0){res.n_peak_rev=std::min(res.n_peak_rev,spin);res.total_rev_deg=std::max(res.total_rev_deg,-(yaw-yaw_rev)*180/M_PI);}
            else{res.n_peak_rev=std::max(res.n_peak_rev,spin);res.total_rev_deg=std::max(res.total_rev_deg,(yaw-yaw_rev)*180/M_PI);}
        }
        if(std::abs(init_spin)<1e-6){if(std::abs(spin)>std::abs(res.n_peak_rev))res.n_peak_rev=spin;res.total_rev_deg=yaw*180/M_PI;}
        res.end_spin=spin;
        if(step==steps) break;
        auto addSt=[&](const State& a,const Deriv& k,double h)->State{return{Quat{a.q.w+h*k.dq.w,a.q.x+h*k.dq.x,a.q.y+h*k.dq.y,a.q.z+h*k.dq.z}.normalized(),a.w_w+k.dw_w*h,a.v_G+k.dv_G*h};};
        Deriv k1=evalDeriv(st),k2=evalDeriv(addSt(st,k1,0.5*dt)),k3=evalDeriv(addSt(st,k2,0.5*dt)),k4=evalDeriv(addSt(st,k3,dt));
        st.q=Quat{st.q.w+(dt/6)*(k1.dq.w+2*k2.dq.w+2*k3.dq.w+k4.dq.w),st.q.x+(dt/6)*(k1.dq.x+2*k2.dq.x+2*k3.dq.x+k4.dq.x),st.q.y+(dt/6)*(k1.dq.y+2*k2.dq.y+2*k3.dq.y+k4.dq.y),st.q.z+(dt/6)*(k1.dq.z+2*k2.dq.z+2*k3.dq.z+k4.dq.z)}.normalized();
        st.w_w+=(k1.dw_w+k2.dw_w*2+k3.dw_w*2+k4.dw_w)*(dt/6);
        st.v_G+=(k1.dv_G+k2.dv_G*2+k3.dv_G*2+k4.dv_G)*(dt/6);
        Mat3 Rn=st.q.toMat3();Vec3 un=Rn.transpose()*Vec3{0,0,1};double cxn,cyn,czn;contactInBody(un,cxn,cyn,czn);
        st.v_G.z=-(st.w_w.cross(Rn*(Vec3{cxn,cyn,czn}-mesh.com))).z;
    }
    return res;
}

void writeSTL(const std::string& path, const ModelMesh& mesh, bool side_print_orient, bool mirror_y=false) {
    std::ofstream out(path, std::ios::binary);
    char header[80] = "100% Infill Homogeneous Rattleback - Zero Voids - Side-Printable";
    out.write(header, 80);
    uint32_t n_tri = (uint32_t)mesh.tris.size();
    out.write(reinterpret_cast<const char*>(&n_tri), 4);
    double min_y=1e9, max_y=-1e9;
    for(const auto& v:mesh.verts){ min_y=std::min(min_y,v.y); max_y=std::max(max_y,v.y); }
    auto xform = [&](Vec3 v)->Vec3 {
        if(mirror_y) v.y = -v.y; // mirror across XZ plane flips chirality (CW <-> CCW)!
        if(!side_print_orient) return v * 1000.0;
        // Rotate +90 deg around X: (x, y, z) -> (x, -z, y - min_y)
        double ymin_use = mirror_y ? -max_y : min_y;
        return Vec3{v.x, -v.z, v.y - ymin_use} * 1000.0;
    };
    for(const auto& t:mesh.tris){
        // If mirrored, flip winding order to preserve outward normals!
        Vec3 a=xform(mesh.verts[t[0]]), b=xform(mesh.verts[t[mirror_y?2:1]]), c=xform(mesh.verts[t[mirror_y?1:2]]);
        Vec3 n=(b-a).cross(c-a).normalized();
        float data[12]={(float)n.x,(float)n.y,(float)n.z,(float)a.x,(float)a.y,(float)a.z,(float)b.x,(float)b.y,(float)b.z,(float)c.x,(float)c.y,(float)c.z};
        out.write(reinterpret_cast<const char*>(data), 48);
        uint16_t attr=0; out.write(reinterpret_cast<const char*>(&attr), 2);
    }
}

int main() {
    // 1. Champion: Pure-Keel Twisted-Deck (bot_skew=0.0 deg, top_skew=-8.5 deg, Garcia-Hubbard Kr=0.078)
    ShapeConfig pure;
    pure.name = "PureKeel_GH_CW";
    pure.rx_bot=0.300; pure.ry_bot=0.0135; pure.bot_skew_deg=0.0;
    pure.rx_top=0.276; pure.ry_top=0.0200; pure.top_skew_deg=-8.5;
    pure.H=0.0175; pure.b_clip=0.0106; pure.x_clip_frac=0.94;

    // 2. Stealth: Opposed Skew (+1.5 deg bot, -4.0 deg top, Kr=0.081)
    ShapeConfig stealth;
    stealth.name = "Stealth_GH_CW";
    stealth.rx_bot=0.300; stealth.ry_bot=0.0135; stealth.bot_skew_deg=1.5;
    stealth.rx_top=0.276; stealth.ry_top=0.0200; stealth.top_skew_deg=-4.0;
    stealth.H=0.0175; stealth.b_clip=0.0106; stealth.x_clip_frac=0.94;

    // 3. Control (0 deg symmetric) for comparison plot!
    ShapeConfig ctrl = pure;
    ctrl.name = "Symmetric_Control";
    ctrl.top_skew_deg = 0.0; ctrl.bot_skew_deg = 0.0;

    auto process = [&](const ShapeConfig& cfg, const std::string& prefix, bool export_files, bool full_robust) {
        ModelMesh mesh = buildMesh(cfg, 360, 64);
        TopologyAudit ta = auditTopology(mesh);
        RattlebackPhysics ph = analyzeDesign(cfg, mesh);

        std::cout << "=== " << cfg.name << " ===\n"
                  << "  Dimensions (L x W x H): " << std::fixed << std::setprecision(2)
                  << mesh.len_mm << " x " << mesh.wid_mm << " x " << mesh.hgt_mm << " mm\n"
                  << "  Mass (PLA 100%, 1.24 g/cm^3): " << mesh.mass*1000 << " g  (Vol: " << mesh.volume*1e6 << " cm^3)\n"
                  << "  COM (body coords, mm): (" << mesh.com.x*1000 << ", " << mesh.com.y*1000 << ", " << mesh.com.z*1000 << ")\n"
                  << "  Equilibrium tilt: " << ph.eq_tilt_deg << " deg, a = " << ph.a*1000 << " mm\n"
                  << "  Dimensionless params: theta=" << std::setprecision(4) << ph.theta
                  << ", phi=" << ph.phi << ", xi=" << std::setprecision(3) << ph.xi_deg << " deg\n"
                  << "  Inertia ratios: alpha=" << ph.alpha << ", beta=" << ph.beta << ", gamma=" << ph.gamma << "\n"
                  << "  Eigenfrequencies: omega_p=" << ph.omega_p << " rad/s, omega_r=" << ph.omega_r << " rad/s\n"
                  << "  Asymmetric torque coeffs: Kp=" << ph.Kp << ", Kr=" << ph.Kr
                  << ", Bondi mu=" << ph.mu_bondi << ", kappa=" << ph.kappa_bondi << "\n"
                  << "  Topology audit: V=" << ta.V << ", E=" << ta.E << ", F=" << ta.F
                  << ", Euler chi=" << ta.euler_chi << ", shells=" << ta.components
                  << ", watertight=" << ta.watertight << ", open=" << ta.open_edges << ", nonmanif=" << ta.nonmanifold_edges << "\n"
                  << "  Side-print audit: bed_pad=" << ph.bed_area_mm2 << " mm^2, max_overhang=" << ph.max_ovh_deg
                  << " deg, tip_thickness=" << ph.tip_thick_mm << " mm\n";

        SimParams sp;
        auto r_ccw = runSimulation(cfg, mesh, ph, +12.0, 0.35, 0.20, sp, export_files ? (prefix + "_ccw_spin.csv") : "");
        auto r_cw  = runSimulation(cfg, mesh, ph, -12.0, 0.35, 0.20, sp, export_files ? (prefix + "_cw_spin.csv") : "");
        auto r_tap = runSimulation(cfg, mesh, ph,   0.0, 4.00, 0.00, sp, export_files ? (prefix + "_tap.csv") : "");
        std::cout << "  Sim +12 rad/s (CCW): rev_t=" << r_ccw.t_reversal << "s, rev_deg=" << r_ccw.total_rev_deg << ", peak=" << r_ccw.n_peak_rev << "\n"
                  << "  Sim -12 rad/s (CW):  rev_t=" << r_cw.t_reversal  << "s, rev_deg=" << r_cw.total_rev_deg  << ", maxR=" << r_cw.max_roll_deg << ", lateR=" << r_cw.late_roll_deg << ", endW=" << r_cw.end_spin << "\n"
                  << "  Sim Tap 4 deg:       rev_deg=" << r_tap.total_rev_deg << ", peak=" << r_tap.n_peak_rev << "\n";

        if (full_robust) {
            SimParams slick{0.18,0.15,0.00025,0.00003,0.0002,7.0}, rough{0.35,0.30,0.00050,0.00010,0.0002,7.0}, lowrr{0.25,0.20,0.00035,0.000025,0.0002,7.0};
            struct Reg { const char* n; double w,p,r; SimParams s; };
            Reg regs[] = {
                {"Slow +7", +7.0, 0.35, 0.20, sp},
                {"Fast +18", +18.0, 0.35, 0.20, sp},
                {"Tiny 0.1deg", +12.0, 0.10, 0.05, sp},
                {"Slick mu.15", +12.0, 0.35, 0.20, slick},
                {"RoughDamp", +12.0, 0.35, 0.20, rough},
                {"StdyFast-16", -16.0, 0.35, 0.20, sp},
                {"StdyExtr-22", -22.0, 0.35, 0.20, sp},
                {"StdyLowRR", -12.0, 0.35, 0.20, lowrr},
            };
            for (const auto& rg : regs) {
                auto rs = runSimulation(cfg, mesh, ph, rg.w, rg.p, rg.r, rg.s);
                std::cout << "    Regime " << std::setw(12) << rg.n << ": rev_t=" << rs.t_reversal
                          << "s, rev_deg=" << rs.total_rev_deg << ", pk=" << rs.n_peak_rev
                          << ", lateR=" << rs.late_roll_deg << ", endW=" << rs.end_spin << "\n";
            }
        }
        std::cout << "\n";

        if (export_files) {
            writeSTL(prefix + "_sideprint_cw_pref.stl", mesh, true, false);
            writeSTL(prefix + "_sideprint_ccw_pref.stl", mesh, true, true);
        }
    };

    ShapeConfig pure_v2;
    pure_v2.name = "PureKeel_V2_QuickSnap_CW";
    pure_v2.H = 0.0170; pure_v2.rx_bot = 0.400; pure_v2.ry_bot = 0.0122; pure_v2.bot_skew_deg = 0.0;
    pure_v2.rx_top = 0.368; pure_v2.ry_top = 0.0195; pure_v2.top_skew_deg = -14.0;
    pure_v2.b_clip = 0.0095; pure_v2.x_clip_frac = 0.94;

    ShapeConfig stealth_v2;
    stealth_v2.name = "Stealth_V2_QuickSnap_CW";
    stealth_v2.H = 0.0168; stealth_v2.rx_bot = 0.385; stealth_v2.ry_bot = 0.0122; stealth_v2.bot_skew_deg = 0.8;
    stealth_v2.rx_top = 0.355; stealth_v2.ry_top = 0.0198; stealth_v2.top_skew_deg = -8.8;
    stealth_v2.b_clip = 0.0095; stealth_v2.x_clip_frac = 0.94;

    process(pure,       "rattleback_pure_keel",              true,  true);
    process(stealth,    "rattleback_stealth",                true,  true);
    process(ctrl,       "rattleback_control",                true,  false);
    process(pure_v2,    "rattleback_pure_keel_v2_quicksnap", true,  true);
    process(stealth_v2, "rattleback_stealth_v2_quicksnap",   true,  true);
    return 0;
}
