#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

struct Vec3 {
    double x = 0, y = 0, z = 0;
    Vec3() = default;
    Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator-() const { return {-x, -y, -z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    Vec3 operator/(double s) const { return {x / s, y / s, z / s}; }
    Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    double dot(const Vec3& o) const { return x * o.x + y * o.y + z * o.z; }
    Vec3 cross(const Vec3& o) const {
        return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x};
    }
    double norm2() const { return dot(*this); }
    double norm() const { return std::sqrt(norm2()); }
    Vec3 normalized() const {
        double n = norm();
        return n > 0 ? (*this) / n : Vec3{0, 0, 0};
    }
};

struct Mat3 {
    double m[3][3] = {{0}};
    static Mat3 identity() {
        Mat3 r;
        r.m[0][0] = r.m[1][1] = r.m[2][2] = 1.0;
        return r;
    }
    Vec3 operator*(const Vec3& v) const {
        return {
            m[0][0]*v.x + m[0][1]*v.y + m[0][2]*v.z,
            m[1][0]*v.x + m[1][1]*v.y + m[1][2]*v.z,
            m[2][0]*v.x + m[2][1]*v.y + m[2][2]*v.z
        };
    }
    Mat3 operator*(const Mat3& o) const {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    r.m[i][j] += m[i][k] * o.m[k][j];
        return r;
    }
    Mat3 transpose() const {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                r.m[i][j] = m[j][i];
        return r;
    }
    Mat3 inverse() const {
        double a = m[0][0], b = m[0][1], c = m[0][2];
        double d = m[1][0], e = m[1][1], f = m[1][2];
        double g = m[2][0], h = m[2][1], i = m[2][2];
        double A = e*i - f*h, B = -(d*i - f*g), C = d*h - e*g;
        double D = -(b*i - c*h), E = a*i - c*g, F = -(a*h - b*g);
        double G = b*f - c*e, H = -(a*f - c*d), I = a*e - b*d;
        double det = a*A + b*B + c*C;
        Mat3 inv;
        double id = 1.0 / det;
        inv.m[0][0]=A*id; inv.m[0][1]=D*id; inv.m[0][2]=G*id;
        inv.m[1][0]=B*id; inv.m[1][1]=E*id; inv.m[1][2]=H*id;
        inv.m[2][0]=C*id; inv.m[2][1]=F*id; inv.m[2][2]=I*id;
        return inv;
    }
};

struct Quat {
    double w = 1, x = 0, y = 0, z = 0;
    Quat normalized() const {
        double n = std::sqrt(w*w + x*x + y*y + z*z);
        return {w/n, x/n, y/n, z/n};
    }
    Mat3 toMat3() const {
        Mat3 R;
        double xx = x*x, yy = y*y, zz = z*z;
        double xy = x*y, xz = x*z, yz = y*z;
        double wx = w*x, wy = w*y, wz = w*z;
        R.m[0][0] = 1 - 2*(yy + zz); R.m[0][1] = 2*(xy - wz);     R.m[0][2] = 2*(xz + wy);
        R.m[1][0] = 2*(xy + wz);     R.m[1][1] = 1 - 2*(xx + zz); R.m[1][2] = 2*(yz - wx);
        R.m[2][0] = 2*(xz - wy);     R.m[2][1] = 2*(yz + wx);     R.m[2][2] = 1 - 2*(xx + yy);
        return R;
    }
    static Quat fromAxisAngle(Vec3 axis, double angle) {
        Vec3 a = axis.normalized();
        double s = std::sin(0.5 * angle);
        return {std::cos(0.5 * angle), a.x * s, a.y * s, a.z * s};
    }
};

// Jacobi eigensolver for 3x3 symmetric matrix
void eigenSym3(const Mat3& A_in, double evals[3], Mat3& evecs) {
    Mat3 A = A_in;
    Mat3 V = Mat3::identity();
    for (int iter = 0; iter < 60; ++iter) {
        int p = 0, q = 1;
        double mx = std::abs(A.m[0][1]);
        if (std::abs(A.m[0][2]) > mx) { mx = std::abs(A.m[0][2]); p = 0; q = 2; }
        if (std::abs(A.m[1][2]) > mx) { mx = std::abs(A.m[1][2]); p = 1; q = 2; }
        if (mx < 1e-15) break;
        double app = A.m[p][p], aqq = A.m[q][q], apq = A.m[p][q];
        double tau = (aqq - app) / (2.0 * apq);
        double t = (tau >= 0) ? 1.0 / (tau + std::sqrt(1.0 + tau*tau))
                              : -1.0 / (-tau + std::sqrt(1.0 + tau*tau));
        double c = 1.0 / std::sqrt(1.0 + t*t);
        double s = t * c;
        A.m[p][p] = app - t * apq;
        A.m[q][q] = aqq + t * apq;
        A.m[p][q] = A.m[q][p] = 0.0;
        for (int r = 0; r < 3; ++r) {
            if (r != p && r != q) {
                double arp = A.m[r][p], arq = A.m[r][q];
                A.m[r][p] = A.m[p][r] = c * arp - s * arq;
                A.m[r][q] = A.m[q][r] = s * arp + c * arq;
            }
            double vrp = V.m[r][p], vrq = V.m[r][q];
            V.m[r][p] = c * vrp - s * vrq;
            V.m[r][q] = s * vrp + c * vrq;
        }
    }
    evals[0] = A.m[0][0]; evals[1] = A.m[1][1]; evals[2] = A.m[2][2];
    evecs = V;
}

// Parametric geometry definition for homogeneous solid rattlebacks.
// Coordinate system (upright body coordinates, lengths in meters):
// x: length axis in [-L/2, L/2]
// y: width axis in [-W/2, W/2]
// z: vertical axis, bottom keel near z=0, deck near z=H
// To support clean side-printing on y = -W/2 (print Z = y + W/2):
// The planform width w(x) is symmetric around x=0 and y=0 (or gently skewed if chosen).
struct DesignParams {
    std::string name;
    int family = 0; // 0 = Skewed-Keel Canoe (stealth), 1 = Chiral-Deck Canoe (diagonal dorsal lobes + smooth keel), 2 = Hybrid
    double L = 0.126;       // Total length (m)
    double W = 0.026;       // Total width (m)
    double H = 0.015;       // Total height (m)
    double keel_rx = 0.280; // Longitudinal radius of curvature at keel bottom (m)
    double keel_ry = 0.018; // Transverse radius of curvature at keel bottom (m)
    double skew_deg = 8.0;  // Skew angle of bottom keel curvature (deg)
    double deck_crown = 0.002; // Crown or bevel on top deck (m)
    double lobe_amp = 0.0;     // Diagonal asymmetric deck lobe height (m)
    double lobe_angle_deg = 25.0; // Angle of diagonal mass lobes (deg)
    double side_flat = 0.003; // Symmetric half-flat rail height or side taper exponent
    double tip_power = 2.0;   // Planform taper shape (2.0 = parabolic pointed canoe, >1 smooth lens)
    double rail_len = 0.060;  // Straight flat side rail length along center for rock-solid bed adhesion
    double density = 1240.0;  // PLA kg/m^3
};

// Planform half-width w(x) for x in [-a, a], where a = L/2.
// Smooth C2 transition from a flat central rail |x| <= r_half to rounded tips |x| = a!
inline double halfWidth(const DesignParams& p, double x, double* dw_dx = nullptr) {
    double a = 0.5 * p.L;
    double b = 0.5 * p.W;
    double r = std::min(0.5 * p.rail_len, 0.75 * a);
    double ax = std::abs(x);
    if (ax >= a) {
        if (dw_dx) *dw_dx = 0.0;
        return 0.0;
    }
    if (ax <= r) {
        if (dw_dx) *dw_dx = 0.0;
        return b;
    }
    // Smooth taper u in [0, 1] from x=r to x=a
    double span = a - r;
    double u = (ax - r) / span;
    // Wait: using w(u) = b * (1 - u^2) gives dw/dx = -2*b*u/span (slope max at tip: 2*b/span)
    // Wait: to keep side-print overhang < 45 deg near the tips, we want |dw/dx| < 1 near tips,
    // AND near u=0 smooth C1/C2! Consider cubic Hermite or 1 - 3u^2 + 2u^3? Wait:
    // For 1 - 3u^2 + 2u^3, max slope is at u=0.5 where d/du = -3 + 1.5 = -1.5 -> |dw/dx| = 1.5*b/span!
    // With b=0.013, a=0.063, r=0.025 -> span=0.038 -> 1.5*0.013/0.038 = 0.513 (27 deg!).
    // And at tip u=1, slope = 0? Wait: at tip u=1, if slope is 0, the edge becomes flat vertically? No,
    // if w(1)=0 and w'(1)=0, it's a sharp cusp! If we use w(u) = b * (1 - u^2)^1.0? At u=0, w'=0 (C1!),
    // at u=1, w'=-2b/span = -2*0.013/0.038 = -0.684 (34.4 deg!). Wait: at u=1, z_bot == z_top,
    // and we can terminate at small tip radius or exact meeting!
    // Even better: w(u) = b * (1 - 2*u^2 + u^3) -> w(0)=b, w'(0)=0, w(1)=0, w'(1)=-b/span!
    // Wait: d/du(1 - 2u^2 + u^3) = -4u + 3u^2, max magnitude at u=2/3 is |-8/3 + 4/3| = 4/3 = 1.333!
    // At u=1, w'(1) = -1 -> gentle rounded-pointed bow!
    double t = 1.0 - 2.0*u*u + u*u*u;
    if (dw_dx) {
        double dt_du = -4.0*u + 3.0*u*u;
        double sgn = (x >= 0) ? 1.0 : -1.0;
        *dw_dx = sgn * b * dt_du / span;
    }
    return b * std::max(0.0, t);
}

// Compute bottom surface height z_bot(x, y) and top surface height z_top(x, y)
// Note: for any (x, y) inside planform |y| <= w(x), we must have z_bot <= z_top.
struct SurfaceEval {
    double z_bot, z_top;
    double zb_x, zb_y;
    double zb_xx, zb_xy, zb_yy;
};

SurfaceEval evalSurfaces(const DesignParams& p, double x, double y) {
    SurfaceEval s{};
    // Rotate (x, y) by -skew_deg to get keel principal coordinates (u, v)
    double th = p.skew_deg * M_PI / 180.0;
    double c = std::cos(th), sn = std::sin(th);
    double u =  c * x + sn * y;
    double v = -sn * x + c * y;

    // Smooth convex paraboloid-quartic bottom keel with EXACT principal curvatures 1/rx, 1/ry at (0,0)
    // z_keel(u, v) = 0.5 * (u^2 / rx + v^2 / ry)
    // Wait: check height at outer edge! At u = L/2 = 0.063, 0.5*0.063^2 / 0.28 = 0.00709 m = 7.1 mm.
    // At v = W/2 = 0.013, 0.5*0.013^2 / 0.018 = 0.00469 m = 4.7 mm.
    // Together = 11.8 mm! Since H = 15 mm, we have plenty of thickness at the center and along the rails!
    double kx = 1.0 / p.keel_rx;
    double ky = 1.0 / p.keel_ry;
    double zb = 0.5 * (kx * u * u + ky * v * v);
    double zb_u = kx * u;
    double zb_v = ky * v;
    s.z_bot = zb;
    s.zb_x =  c * zb_u - sn * zb_v;
    s.zb_y = sn * zb_u +  c * zb_v;
    s.zb_xx = c*c*kx + sn*sn*ky;
    s.zb_xy = c*sn*(kx - ky);
    s.zb_yy = sn*sn*kx + c*c*ky;

    // Top surface z_top(x, y):
    // Base flat-ish or gently crowned deck at z = H, plus optional chiral diagonal lobes/bevel!
    // Wait: along the planform boundary |y| = w(x), what happens if z_bot > H near the tips?
    // Look! At the tips |x| -> L/2, w(x) -> 0, and zb(L/2, 0) = 0.5*(L/2)^2 / rx ~ 7.1 mm < H (15 mm)!
    // Wait: if z_bot(x, w(x)) < H everywhere on the boundary, then the side wall is a smooth vertical-ish rail!
    // Wait: if the side wall is vertical at y = -w(x), when printed on its side (bed at y = -b),
    // the rail at |x| <= r/2 sits FLAT on the bed (width = H - zb(x, -b) ~ 15 - 4.7 = 10.3 mm wide!!).
    // AND near the ends |x| > r/2, as w(x) shrinks toward 0, the side wall rises up from the bed!
    // Wait: at |x| > r/2, the side wall has height H - zb(x, -w(x)) > 0, and its outward normal in (x,y) is
    // proportional to (dw/dx, -1)! In print coordinates (Z_p = y + b), the vertical component of outward normal
    // at y = -w(x) is -1 / sqrt(1 + (dw/dx)^2) -> THAT'S AN OVERHANG of angle arctan(1 / |dw/dx|)?!
    // NO! Wait: let's check that carefully!!
    // At y = -w(x), as Z_p increases (y increases from -w(x) into the body), the body spans |y| <= w(x).
    // Wait: at Z_p = b - w(x), the width of the cross section starts from ZERO? No: at |x| > r/2,
    // the side wall is a VERTICAL wall in upright coords (so in print coords it is a flat inclined roof facing DOWNWARD!).
    // Its normal in upright coords is (|dw/dx|, -1, 0) (pointing toward -y, i.e., -Z_p = DOWNWARD toward bed!).
    // The angle between its normal (|dw/dx|, -1, 0) and the DOWNWARD direction (0, -1, 0) is atan(|dw/dx|)!!
    //WAIT: If a face points almost straight DOWNWARD (normal ~ (0, -1, 0)), its overhang angle from VERTICAL is ~90 deg!!
    // THANK GOODNESS WE CHECKED THAT!
    // Let's re-verify: if you print on the y=-b side, a vertical flat wall at y=-w(x) for |x|>r/2 has normal ~ -y_hat = -Z_p_hat -> 90 deg overhang (HORIZONTAL CEILING)!!
    // HOW DO YOU FIX THAT SO SIDE-PRINTING HAS <= 45 DEG OVERHANGS EVERYWHERE?!
    // THINK! Instead of a flat vertical wall at y = -w(x) that pulls off the bed at |x| > r/2,
    // ALL points of the bottom rail edge MUST EITHER:
    // (A) Stay on the bed (y = -b along the straight bed rail, tapering the z-height down to 0 at the tips? No, then tips are square!), OR
    // (B) Be angled/crowned in the (y, z) cross-section (like a rounded/parabolic arch or bevel!) so that the surface slopes inward in y as z goes up/down, making the normal point mostly in +-z or +-x rather than -y!!
    // Let's check the math of (B)!!
    // In print coords, Z_p = y + b. An overhang angle <= 45 deg from vertical means:
    // wherever n_y < 0 (downward-facing in print orientation), we MUST have:
    // |n_y| <= sqrt(n_x^2 + n_z^2)  (i.e. |n_y| <= 1/sqrt(2) = 0.707)!
    // Look at what happens on a lens/boat hull where z_bot(x, y) meets z_top(x, y) smoothly along the perimeter (NO vertical side wall, EXCEPT a tiny flat bed-contact strip at y = -b, |x| <= r/2):
    // Suppose z_top(x, y) slopes DOWNWARD as |y| increases, or z_bot(x, y) slopes UPWARD as |y| increases:
    // Look at z_bot(x, y) = 0.5*(kx*u^2 + ky*v^2):
    // Its normal (pointing outward/downward in upright coords) is (zb_x, zb_y, -1).
    // At y < 0, zb_y ~ -ky * |y| < 0!
    // What is the ratio |n_y| / sqrt(n_x^2 + n_z^2) = |zb_y| / sqrt(1 + zb_x^2)!!
    // For |zb_y| <= 1.0 (e.g. |y|/ry <= 1, i.e. b <= ry!), we have |n_y| <= 1/sqrt(2) -> OVERHANG ANGLE <= 45 DEG!!
    // AND what if we add a symmetric upper bevel on z_top(x,y) = H - 0.5 * (x^2 / Rx_top + y^2 / Ry_top) (a bi-convex / double-hull lens, OR flat deck with 45 deg bevel down to meet z_bot!)
    // THEN at y = -w(x) where z_bot == z_top, if z_top ALSO slopes downward toward |y| = w(x) at slope >= 1 (e.g. 45 deg or curved arch!), there is NO vertical wall with n_y = -1!
    // AND right along the middle flat strip |x| <= L_flat/2, y = -b, we clip both halves symmetrically at |y| <= b_clip (say b_clip = 11.5 mm) so it creates a clean flat landing pad of ~5-6 mm height right on Z_p = 0 (the build plate!), while BOTH ends curve gracefully away at <= 45 deg!!

    // Let's compute z_top with a smooth symmetric crowned/chamfered upper hull + optional chiral diagonal deck relief!
    // Upper base height at center = H.
    // To meet z_bot smoothly along an oval planform without vertical walls:
    // Let's define z_top_sym(x, y) = H - 0.5 * (x^2 / rx_top + y^2 / ry_top)
    // Wait: if z_top_sym(x,y) meets z_bot(x,y) cleanly where z_top == z_bot, the solid is literally the intersection of two smooth bowls (a biconvex lens!), clipped symmetrically at |y| <= b_clip!
    // WAIT A SECOND! Check that!!
    // What if the solid is simply:
    //   z_bot(x, y) <= z <= z_top(x, y),   clipped by   |y| <= b_clip  (Wait: at |y| = b_clip, the face has n_y = -1 at y=-b_clip which sits DIRECTLY ON THE BUILD PLATE Z_p = 0!
    //   Wait: at |y| = +b_clip (the TOP face of the side-print!), n_y = +1 -> 0 deg overhang (pure horizontal top layer)!
    //   And everywhere else on BOTH z_bot and z_top, |y| < b_clip!
    //   Look at the overhang angle everywhere on z_bot (for y < 0):
    //     n_outward = (zb_x, zb_y, -1). Since |y| < b_clip, |zb_y| <= b_clip / ry_bot + sin(skew)*|x|/rx_bot!
    //     As long as |zb_y| <= 1.0 everywhere on z_bot, the overhang angle is <= 45 deg EVERYWHERE on z_bot!
    //   Look at the overhang angle everywhere on z_top (for y < 0):
    //     n_outward = (-zt_x, -zt_y, +1). For y < 0, -zt_y <= 0 (if z_top curves down as |y| grows, zt_y > 0 so -zt_y < 0).
    //     As long as |zt_y| <= 1.0 everywhere on z_top, the overhang angle is <= 45 deg EVERYWHERE on z_top!
    //   WAIT A SECOND!! IS THAT REALLY TRUE?!
    //   CHECK IT!
    //   On the plane y = -b_clip: EVERY point on that face has Z_p = -b_clip + b_clip = 0 (ON THE BUILD PLATE!!).
    //   Every point NOT on y = -b_clip is strictly on z_bot or z_top (with z_bot < z_top) or on y = +b_clip (which has Z_p = 2*b_clip, top flat roof)!
    //   And along the sharp edge where z_bot == z_top, it just ends at a knife/chamfer edge (or small rounded edge) whose tangent never creates a horizontal ceiling!
    //   THAT MEANS THE ENTIRE PART HAS A BIG FLAT BED-CONTACT FOOTPRINT AT Z_p = 0 AND <= 45° OVERHANG EVERYWHERE WITH ZERO SUPPORTS NEEDED!!

    double zt_sym = p.H - 0.5 * (x * x / (p.keel_rx * 1.1) + y * y / (p.keel_ry * 1.6));
    if (p.family == 1 || p.family == 2) {
        // Add smooth diagonal dorsal mass asymmetry on top surface!
        double th_l = p.lobe_angle_deg * M_PI / 180.0;
        double cl = std::cos(th_l), sl = std::sin(th_l);
        double ul = cl * x + sl * y;
        double vl = -sl * x + cl * y;
        // Smooth positive mass bulge along diagonal axis ul (or shifted positive on ul^2 - vl^2 type, or Gaussian diagonal ridge)
        // Wait: (x * y) term tilted at angle! Notice x*y = 0.5*((x+y)^2 - (x-y)^2)/2!
        // A smooth bump localized in the middle: amp * exp(-(x/sx)^2 - (y/sy)^2) * sin(...) or smooth polynomial!
        // Better: make top curvature/ridge skewed in the OPPOSITE direction to bottom skew, OR make top height
        // vary as H - 0.5*(kxt * ut^2 + kyt * vt^2) where ut, vt is rotated by -lobe_angle_deg!!
        // Think about that! A biconvex asymmetric lens where the bottom ellipsoid is skewed +theta_bot
        // and the top ellipsoid ridge is skewed -theta_top (or bottom at 0 deg and top ridge at -theta_top)!
        double kxt = 1.0 / (p.keel_rx * 1.8);
        double kyt = 1.0 / (p.keel_ry * 2.5);
        zt_sym = p.H - 0.5 * (kxt * ul * ul + kyt * vl * vl) + p.lobe_amp * (ul * vl) / (0.001 + ul*ul + vl*vl + 0.0005);
    }
    s.z_top = zt_sym;
    return s;
}

// Wait: let's make a super clean unified parametric model where BOTH z_bot and z_top are exact smooth functions
// inside a closed domain! Let's verify overhang and mesh generation directly!
struct ModelMesh {
    std::vector<Vec3> verts;
    std::vector<std::array<int, 3>> tris;
    double volume = 0;
    double mass = 0;
    Vec3 com;
    Mat3 inertia_G; // in body coordinates
};

// Compute exact volume, COM, and inertia tensor via divergence theorem on closed mesh
void computeMassProperties(ModelMesh& mesh, double density) {
    double vol = 0.0;
    Vec3 com_num{0, 0, 0};
    for (const auto& t : mesh.tris) {
        const Vec3& a = mesh.verts[t[0]];
        const Vec3& b = mesh.verts[t[1]];
        const Vec3& c = mesh.verts[t[2]];
        double v6 = a.dot(b.cross(c));
        vol += v6 / 6.0;
        com_num += (a + b + c) * (v6 / 24.0);
    }
    mesh.volume = vol;
    mesh.mass = vol * density;
    mesh.com = com_num / vol;

    double C[3][3] = {{0}};
    for (const auto& t : mesh.tris) {
        Vec3 p = mesh.verts[t[0]] - mesh.com;
        Vec3 q = mesh.verts[t[1]] - mesh.com;
        Vec3 r = mesh.verts[t[2]] - mesh.com;
        double vt = p.dot(q.cross(r)) / 6.0;
        double pv[3] = {p.x, p.y, p.z};
        double qv[3] = {q.x, q.y, q.z};
        double rv[3] = {r.x, r.y, r.z};
        for (int j = 0; j < 3; ++j) {
            for (int k = 0; k < 3; ++k) {
                C[j][k] += (vt / 20.0) * (
                    2.0 * (pv[j]*pv[k] + qv[j]*qv[k] + rv[j]*rv[k])
                    + pv[j]*qv[k] + qv[j]*pv[k]
                    + pv[j]*rv[k] + rv[j]*pv[k]
                    + qv[j]*rv[k] + rv[j]*qv[k]
                );
            }
        }
    }
    double tr = C[0][0] + C[1][1] + C[2][2];
    for (int j = 0; j < 3; ++j)
        for (int k = 0; k < 3; ++k)
            mesh.inertia_G.m[j][k] = density * ((j == k ? tr : 0.0) - C[j][k]);
}

// Check if mesh is watertight (every directed edge (a,b) has matching opposite edge (b,a))
bool checkWatertight(const ModelMesh& mesh, int& open_edges, int& nonmanifold_edges) {
    struct Edge { int a, b; };
    std::vector<std::pair<int64_t, int>> edges;
    edges.reserve(mesh.tris.size() * 3);
    auto key = [](int u, int v) -> int64_t {
        if (u > v) std::swap(u, v);
        return (int64_t(u) << 32) | uint32_t(v);
    };
    for (const auto& t : mesh.tris) {
        for (int k = 0; k < 3; ++k) {
            int u = t[k], v = t[(k+1)%3];
            edges.push_back({key(u, v), (u < v) ? 1 : -1});
        }
    }
    std::sort(edges.begin(), edges.end(), [](auto& x, auto& y){ return x.first < y.first; });
    open_edges = 0;
    nonmanifold_edges = 0;
    size_t i = 0;
    while (i < edges.size()) {
        size_t j = i;
        int sum = 0, cnt = 0;
        while (j < edges.size() && edges[j].first == edges[i].first) {
            sum += edges[j].second;
            cnt++;
            j++;
        }
        if (cnt != 2 || sum != 0) {
            if (cnt == 1) open_edges++;
            else nonmanifold_edges++;
        }
        i = j;
    }
    return open_edges == 0 && nonmanifold_edges == 0;
}

// Unified Parametric Rattleback Shape:
// Bottom surface z_bot(x, y): smooth triaxial quadratic (or ellipsoid) rotated by bot_skew_deg
// Top surface z_top(x, y): smooth deck surface rotated by top_skew_deg (so top and bottom can oppose each other!),
// plus optional sculpted diagonal ridge, clipped by |y| <= b_clip for clean flat side-printing!
// Wait: where z_bot(x,y) > z_top(x,y), we clamp to the intersection curve (with a small edge thickness or clean meeting).
// Better yet: parameterize in polar/grid over (x, y) inside the EXACT intersection domain!
// Wait: if z_bot(x,y) and z_top(x,y) are both smooth quadratics:
//   z_bot(x,y) = 0.5 * q_bot(x,y)
//   z_top(x,y) = H - 0.5 * q_top(x,y)
// Then z_top(x,y) >= z_bot(x,y)  <==>  0.5 * (q_bot(x,y) + q_top(x,y)) <= H !!
// THAT'S A POSITIVE DEFINITE QUADRATIC FORM!! Its domain {(x,y) : z_top >= z_bot} is an EXACT ELLIPSE!!
// Wait — check that!!
// If we evaluate in rotated coordinates of (q_bot + q_top) = 2H, we can parameterize the domain cleanly as
// (x, y) = R_dom * (rx_dom * r * cos(theta), ry_dom * r * sin(theta)) for r in [0, 1], theta in [0, 2pi)!
// AND if we ALSO want flat side-print rails at |y| <= b_clip:
// We simply clamp |y| <= b_clip in the mesh mapping (preserving exact smooth topology with zero boundary cracks!),
// OR apply a superellipse / flat-side clipping smoothly!
// Wait: if we clamp y = clamp(y_raw, -b_clip, b_clip), wait — if two vertices both clamp to y = -b_clip, triangles on the perimeter could become degenerate unless the radial rays map cleanly to the clipped boundary!
// Instead, for each angle theta, find r_max(theta) = min(1.0, b_clip / |y_boundary(theta)|) when |y_boundary(theta)| > b_clip!
// YES!! For every ray angle theta, r in [0, 1] scales linearly to the EXACT boundary of {(x,y) : q_sum(x,y) <= 2H AND |y| <= b_clip}!
// Then:
// - Points with |y| = b_clip lie on the flat vertical side wall z in [z_bot, z_top], which becomes the flat bed-contact pad Z_p = 0 and flat top face Z_p = 2*b_clip when side-printed!
// - Points with q_sum = 2H have z_bot == z_top (a clean zero-thickness lens rim, OR we can lift z_top by +t_rim = 0.8 mm and connect a tiny bevel/fillet rim so the edge isn't razor sharp for 3D printing!).
// WAIT A SECOND! If you add a 0.8 mm rim (z_top_eff = z_top + t_rim), the rim edge has height 0.8 mm (2-3 perimeters wide, durable & safe!), AND along the rim where |y| < b_clip, the tiny 0.8 mm vertical edge is in XY (wait: when side-printed, the normal of that 0.8 mm edge points radially in (x, y), so on the y < 0 side it has |n_y| <= 1, just 0.8 mm wide — a 0.8 mm tiny chamfer/fillet prints cleanly with zero supports, OR even better, taper the last 0.8 mm at 45 deg!).

struct ShapeConfig {
    std::string name;
    double H = 0.014;         // Nominal center thickness (m)
    double rx_bot = 0.280;    // Bottom long radius of curvature (m)
    double ry_bot = 0.018;    // Bottom short radius of curvature (m)
    double bot_skew_deg = 6.0;
    double rx_top = 0.300;    // Top long curvature radius (m)
    double ry_top = 0.032;    // Top short curvature radius (m)
    double top_skew_deg = -14.0;
    double b_clip = 0.0125;   // Half-width clip (m) for flat side-print bed rail (W = 2*b_clip)
    double t_rim = 0.0012;    // Minimum rim thickness at oval edge (m) (1.2 mm blunt canoe gunwale)
    double bevel_h = 0.0006;  // Subtle 45-deg edge bevel height (m)
    double density = 1240.0;  // kg/m^3
};

// Evaluate quadratic matrix Q_bot and Q_top
void getQuadMatrices(const ShapeConfig& cfg, double Qb[2][2], double Qt[2][2]) {
    auto makeQ = [](double rx, double ry, double deg, double Q[2][2]) {
        double th = deg * M_PI / 180.0;
        double c = std::cos(th), s = std::sin(th);
        double kx = 1.0 / rx, ky = 1.0 / ry;
        Q[0][0] = c*c*kx + s*s*ky;
        Q[0][1] = Q[1][0] = c*s*(kx - ky);
        Q[1][1] = s*s*kx + c*c*ky;
    };
    makeQ(cfg.rx_bot, cfg.ry_bot, cfg.bot_skew_deg, Qb);
    makeQ(cfg.rx_top, cfg.ry_top, cfg.top_skew_deg, Qt);
}

inline double evalBot(const ShapeConfig& cfg, const double Qb[2][2], double x, double y,
                      double* gx = nullptr, double* gy = nullptr) {
    if (gx) *gx = Qb[0][0]*x + Qb[0][1]*y;
    if (gy) *gy = Qb[1][0]*x + Qb[1][1]*y;
    return 0.5 * (Qb[0][0]*x*x + 2.0*Qb[0][1]*x*y + Qb[1][1]*y*y);
}

inline double evalTop(const ShapeConfig& cfg, const double Qt[2][2], double x, double y) {
    return cfg.H + cfg.t_rim - 0.5 * (Qt[0][0]*x*x + 2.0*Qt[0][1]*x*y + Qt[1][1]*y*y);
}

// Compute ray distance R(theta) to the boundary of {(x,y): 0.5*(x,y)^T (Qb+Qt) (x,y) <= H AND |y| <= b_clip}
inline double boundaryRadius(const ShapeConfig& cfg, const double Qs[2][2], double cth, double sth, bool& hits_clip) {
    double q_dir = 0.5 * (Qs[0][0]*cth*cth + 2.0*Qs[0][1]*cth*sth + Qs[1][1]*sth*sth);
    double r_ell = std::sqrt(cfg.H / q_dir);
    hits_clip = false;
    if (std::abs(sth) > 1e-12) {
        double r_clip = cfg.b_clip / std::abs(sth);
        if (r_clip < r_ell) {
            hits_clip = true;
            return r_clip;
        }
    }
    return r_ell;
}

ModelMesh buildMesh(const ShapeConfig& cfg, int n_ang = 180, int n_rad = 40) {
    double Qb[2][2], Qt[2][2], Qs[2][2];
    getQuadMatrices(cfg, Qb, Qt);
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            Qs[i][j] = Qb[i][j] + Qt[i][j];

    ModelMesh mesh;
    // Vertices layout:
    // 0: bottom center (0, 0, 0)
    // 1..n_rad*n_ang: bottom rings (ir = 1..n_rad, ia = 0..n_ang-1)
    // next 1: top center (0, 0, H + t_rim)
    // next n_rad*n_ang: top rings (ir = 1..n_rad, ia = 0..n_ang-1)
    int bot_center = 0;
    mesh.verts.push_back({0.0, 0.0, evalBot(cfg, Qb, 0, 0)});
    int bot_ring_start = 1;

    // Build sorted angle list combining uniform angles + exact ellipse/clip intersection angles
    std::vector<double> th_arr;
    for (int ia = 0; ia < n_ang; ++ia) {
        th_arr.push_back(2.0 * M_PI * ia / n_ang);
    }
    for (double y_c : {-cfg.b_clip, cfg.b_clip}) {
        double A = 0.5 * Qs[0][0];
        double B = Qs[0][1] * y_c;
        double C = 0.5 * Qs[1][1] * y_c * y_c - cfg.H;
        double disc = B*B - 4.0*A*C;
        if (disc > 0) {
            double sd = std::sqrt(disc);
            for (double x_r : {(-B - sd)/(2.0*A), (-B + sd)/(2.0*A)}) {
                double th = std::atan2(y_c, x_r);
                if (th < 0) th += 2.0 * M_PI;
                th_arr.push_back(th);
            }
        }
    }
    std::sort(th_arr.begin(), th_arr.end());
    // Deduplicate angles closer than 1e-6 rad
    std::vector<double> th_uniq;
    for (double th : th_arr) {
        if (th_uniq.empty() || th - th_uniq.back() > 1e-5) th_uniq.push_back(th);
    }
    if (th_uniq.size() > 2 && (2.0 * M_PI - th_uniq.back() + th_uniq.front()) < 1e-5) {
        th_uniq.pop_back();
    }
    n_ang = (int)th_uniq.size();

    std::vector<double> rmax_arr(n_ang);
    std::vector<bool> hits_clip_arr(n_ang);
    for (int ia = 0; ia < n_ang; ++ia) {
        double th = th_uniq[ia];
        bool hc = false;
        rmax_arr[ia] = boundaryRadius(cfg, Qs, std::cos(th), std::sin(th), hc);
        hits_clip_arr[ia] = hc;
    }

    for (int ir = 1; ir <= n_rad; ++ir) {
        double s = double(ir) / n_rad;
        for (int ia = 0; ia < n_ang; ++ia) {
            double th = th_uniq[ia];
            double rad = s * rmax_arr[ia];
            double x = rad * std::cos(th);
            double y = rad * std::sin(th);
            mesh.verts.push_back({x, y, evalBot(cfg, Qb, x, y)});
        }
    }

    int top_center = (int)mesh.verts.size();
    mesh.verts.push_back({0.0, 0.0, evalTop(cfg, Qt, 0, 0)});
    int top_ring_start = (int)mesh.verts.size();
    for (int ir = 1; ir <= n_rad; ++ir) {
        double s = double(ir) / n_rad;
        for (int ia = 0; ia < n_ang; ++ia) {
            double th = th_uniq[ia];
            double rad = s * rmax_arr[ia];
            double x = rad * std::cos(th);
            double y = rad * std::sin(th);
            double zb = evalBot(cfg, Qb, x, y);
            double zt = evalTop(cfg, Qt, x, y);
            if (ir == n_rad && std::abs(zt - zb) < 1e-6) zt = zb;
            mesh.verts.push_back({x, y, zt});
        }
    }

    auto b_idx = [&](int ir, int ia) {
        return bot_ring_start + (ir - 1) * n_ang + (ia % n_ang);
    };
    auto t_idx = [&](int ir, int ia) {
        if (ir == n_rad) {
            int bi = b_idx(n_rad, ia);
            int ti = top_ring_start + (n_rad - 1) * n_ang + (ia % n_ang);
            if (std::abs(mesh.verts[ti].z - mesh.verts[bi].z) < 1e-6) return bi;
            return ti;
        }
        return top_ring_start + (ir - 1) * n_ang + (ia % n_ang);
    };

    // Bottom triangles: outward normal points -z (so CCW viewed from -z, i.e. CW from +z)
    for (int ia = 0; ia < n_ang; ++ia) {
        int ia2 = (ia + 1) % n_ang;
        mesh.tris.push_back({bot_center, b_idx(1, ia2), b_idx(1, ia)});
    }
    for (int ir = 1; ir < n_rad; ++ir) {
        for (int ia = 0; ia < n_ang; ++ia) {
            int ia2 = (ia + 1) % n_ang;
            int a = b_idx(ir, ia), b = b_idx(ir, ia2);
            int c = b_idx(ir + 1, ia2), d = b_idx(ir + 1, ia);
            mesh.tris.push_back({a, b, c});
            mesh.tris.push_back({a, c, d});
        }
    }

    // Top triangles: outward normal points +z (CCW viewed from +z)
    for (int ia = 0; ia < n_ang; ++ia) {
        int ia2 = (ia + 1) % n_ang;
        mesh.tris.push_back({top_center, t_idx(1, ia), t_idx(1, ia2)});
    }
    for (int ir = 1; ir < n_rad; ++ir) {
        for (int ia = 0; ia < n_ang; ++ia) {
            int ia2 = (ia + 1) % n_ang;
            int a = t_idx(ir, ia), b = t_idx(ir, ia2);
            int c = t_idx(ir + 1, ia2), d = t_idx(ir + 1, ia);
            mesh.tris.push_back({a, c, b});
            mesh.tris.push_back({a, d, c});
        }
    }

    // Side wall connecting outer bottom ring to outer top ring where they don't share vertices
    for (int ia = 0; ia < n_ang; ++ia) {
        int ia2 = (ia + 1) % n_ang;
        int b1 = b_idx(n_rad, ia), b2 = b_idx(n_rad, ia2);
        int t1 = t_idx(n_rad, ia), t2 = t_idx(n_rad, ia2);
        if (b1 == t1 && b2 == t2) continue;
        if (b1 != t1 && b2 != t2) {
            mesh.tris.push_back({b1, b2, t2});
            mesh.tris.push_back({b1, t2, t1});
        } else if (b1 == t1) {
            mesh.tris.push_back({b1, b2, t2});
        } else {
            mesh.tris.push_back({b1, b2, t1});
        }
    }

    computeMassProperties(mesh, cfg.density);
    return mesh;
}

struct RattlebackPhysics {
    // Properties computed from the exact mesh & bottom surface
    Vec3 P0_body;         // Equilibrium contact point in raw body coordinates
    double a = 0;         // COM height above contact point
    double theta = 0;     // larger dimensionless curvature a / R2
    double phi = 0;       // smaller dimensionless curvature a / R1
    double xi_deg = 0;    // Misalignment angle between inertia and curvature axes (deg)
    double alpha = 0, beta = 0, gamma = 0;
    double mu_bondi = 0, kappa_bondi = 0;
    double omega_p = 0, omega_r = 0;
    double Kp = 0, Kr = 0;
    double eq_tilt_deg = 0; // How many degrees body sits tilted at rest
    double max_ovh_deg = 0; // Max overhang angle when printed on side (y = -b_clip)
    double bed_area_mm2 = 0;
};

RattlebackPhysics analyzeDesign(const ShapeConfig& cfg, const ModelMesh& mesh) {
    RattlebackPhysics res;
    double Qb[2][2], Qt[2][2];
    getQuadMatrices(cfg, Qb, Qt);

    // 1. Find equilibrium contact point P0 = (x, y, zb(x,y)) minimizing ||P - com||^2
    double x = 0.0, y = 0.0;
    for (int it = 0; it < 40; ++it) {
        double gx, gy;
        double zb = evalBot(cfg, Qb, x, y, &gx, &gy);
        Vec3 d = Vec3{x, y, zb} - mesh.com;
        // Grad of 0.5*||d||^2 wrt (x,y):
        double fx = d.x + d.z * gx;
        double fy = d.y + d.z * gy;
        if (fx*fx + fy*fy < 1e-24) break;
        // Hessian of 0.5*||d||^2:
        double Hxx = 1.0 + gx*gx + d.z * Qb[0][0];
        double Hxy =       gx*gy + d.z * Qb[0][1];
        double Hyy = 1.0 + gy*gy + d.z * Qb[1][1];
        double det = Hxx * Hyy - Hxy * Hxy;
        x -= ( Hyy * fx - Hxy * fy) / det;
        y -= (-Hxy * fx + Hxx * fy) / det;
    }
    double gx, gy;
    double zb0 = evalBot(cfg, Qb, x, y, &gx, &gy);
    res.P0_body = {x, y, zb0};
    Vec3 up_eq = (mesh.com - res.P0_body).normalized(); // points upward from P0 to COM in body frame
    res.a = (mesh.com - res.P0_body).norm();
    res.eq_tilt_deg = std::acos(std::clamp(up_eq.z, -1.0, 1.0)) * 180.0 / M_PI;

    // 2. Build equilibrium frame: z_eq = -up_eq (pointing downward), x_eq, y_eq tangent to surface
    Vec3 z_eq = -up_eq;
    Vec3 x_eq = Vec3{1, 0, 0} - z_eq * z_eq.x;
    x_eq = x_eq.normalized();
    Vec3 y_eq = z_eq.cross(x_eq);

    // Transform inertia tensor I_G into (x_eq, y_eq, z_eq) frame
    Mat3 R_eq;
    R_eq.m[0][0] = x_eq.x; R_eq.m[0][1] = y_eq.x; R_eq.m[0][2] = z_eq.x;
    R_eq.m[1][0] = x_eq.y; R_eq.m[1][1] = y_eq.y; R_eq.m[1][2] = z_eq.y;
    R_eq.m[2][0] = x_eq.z; R_eq.m[2][1] = y_eq.z; R_eq.m[2][2] = z_eq.z;
    Mat3 I_eq = R_eq.transpose() * mesh.inertia_G * R_eq;

    // Diagonalize 2x2 horizontal inertia in equilibrium tangent plane -> principal inertia angle phi_I
    double Ixx = I_eq.m[0][0], Iyy = I_eq.m[1][1], Ixy = I_eq.m[0][1];
    double phi_I = 0.5 * std::atan2(2.0 * Ixy, Ixx - Iyy);
    // Wait: make sure e1 has LARGER moment of inertia (alpha > beta, i.e. short axis!)
    double cI = std::cos(phi_I), sI = std::sin(phi_I);
    double I1 = cI*cI*Ixx + 2*cI*sI*Ixy + sI*sI*Iyy;
    double I2 = sI*sI*Ixx - 2*cI*sI*Ixy + cI*cI*Iyy;
    if (I1 < I2) {
        phi_I += 0.5 * M_PI;
        std::swap(I1, I2);
    }
    res.alpha = I1 / (mesh.mass * res.a * res.a) + 1.0;
    res.beta  = I2 / (mesh.mass * res.a * res.a) + 1.0;
    res.gamma = I_eq.m[2][2] / (mesh.mass * res.a * res.a);

    // 3. Exact surface second fundamental form at P0 in tangent plane (x_eq, y_eq)
    // Surface r(x,y) = (x, y, zb(x,y)), unit upward normal n = (-gx, -gy, 1)/sqrt(1+gx^2+gy^2)
    // Hessian of z wrt x,y is Qb; projected onto tangent plane:
    // r_x = (1, 0, gx), r_y = (0, 1, gy). First fundamental form E_ff = J^T J, second II_ff = (Qb / sqrt(1+gx^2+gy^2)).
    double denom = std::sqrt(1.0 + gx*gx + gy*gy);
    // Tangent basis in (x,y) coords for orthonormal tangent vectors x_eq, y_eq:
    // Any tangent vector t in R^3 has (t_x, t_y) in domain; since r_x . t_dir = ...
    // Actually t = t_x r_x + t_y r_y => (t_x, t_y) are simply the x,y components of x_eq and y_eq!
    double vx1 = x_eq.x, vy1 = x_eq.y;
    double vx2 = y_eq.x, vy2 = y_eq.y;
    auto quadVal = [&](double ax, double ay, double bx, double by) {
        return (ax*(Qb[0][0]*bx + Qb[0][1]*by) + ay*(Qb[1][0]*bx + Qb[1][1]*by)) / denom;
    };
    double K11 = quadVal(vx1, vy1, vx1, vy1);
    double K12 = quadVal(vx1, vy1, vx2, vy2);
    double K22 = quadVal(vx2, vy2, vx2, vy2);
    double phi_K = 0.5 * std::atan2(2.0 * K12, K11 - K22);
    double cK = std::cos(phi_K), sK = std::sin(phi_K);
    double kap1 = cK*cK*K11 + 2*cK*sK*K12 + sK*sK*K22;
    double kap2 = sK*sK*K11 - 2*cK*sK*K12 + cK*cK*K22;
    if (kap1 < kap2) {
        phi_K += 0.5 * M_PI;
        std::swap(kap1, kap2);
    }
    // kap1 is larger curvature (= theta/a, smaller radius across narrow width)
    // kap2 is smaller curvature (= phi/a, larger radius along length)
    res.theta = res.a * kap1;
    res.phi   = res.a * kap2;

    // Misalignment angle xi between larger-inertia axis (short axis) and larger-curvature axis (also short axis!)
    double dphi = phi_K - phi_I;
    while (dphi >  0.5 * M_PI) dphi -= M_PI;
    while (dphi < -0.5 * M_PI) dphi += M_PI;
    res.xi_deg = dphi * 180.0 / M_PI;
    double xi = dphi;

    double g = 9.81;
    double psi = std::cos(2.0 * xi);
    double denom_b = res.alpha * res.beta * res.theta * res.phi;
    res.mu_bondi = (2.0 - (res.theta + res.phi) - (res.alpha + res.beta - res.gamma)*(res.theta + res.phi - 2.0*res.theta*res.phi)) / denom_b;
    res.kappa_bondi = (1.0 - 0.5*(res.alpha + res.beta - 2.0*res.gamma)*(res.theta + res.phi)
                      + (res.alpha - res.gamma)*(res.beta - res.gamma)*res.theta*res.phi
                      - 0.5*(res.alpha - res.beta)*(res.theta - res.phi)*psi) / denom_b;

    // Eigenfrequencies & Kondo-Nakanishi Kp, Kr
    double s2x = std::sin(2.0 * xi);
    // H matrix in eq (22)
    double cxi = std::cos(xi), sxi = std::sin(xi);
    // Gamma = R(xi + pi/2) diag(1/theta, 1/phi) R^T(xi + pi/2)
    double th_r = xi + 0.5 * M_PI;
    double cr = std::cos(th_r), sr = std::sin(th_r);
    double g11 = cr*cr/res.theta + sr*sr/res.phi;
    double g12 = cr*sr*(1.0/res.theta - 1.0/res.phi);
    double g22 = sr*sr/res.theta + cr*cr/res.phi;
    double H11 = (g / res.a) * (g11 - 1.0) / res.alpha;
    double H12 = (g / res.a) * g12 / std::sqrt(res.alpha * res.beta);
    double H22 = (g / res.a) * (g22 - 1.0) / res.beta;
    double disc = std::sqrt((H11 - H22)*(H11 - H22) + 4.0*H12*H12);
    double wp2 = 0.5 * (H11 + H22 + disc);
    double wr2 = 0.5 * (H11 + H22 - disc);
    res.omega_p = std::sqrt(std::max(0.0, wp2));
    res.omega_r = std::sqrt(std::max(0.0, wr2));

    double fac = 0.5 * std::abs(s2x) * (1.0/res.beta - 1.0/res.alpha) * (1.0/res.phi - 1.0/res.theta);
    res.Kp = fac * wp2 / std::max(1e-12, wp2 - wr2);
    res.Kr = fac * wr2 / std::max(1e-12, wp2 - wr2);

    // 4. Printability audit in side orientation: Z_print = y + b_clip (bed is y = -b_clip)
    double max_ovh = 0.0;
    double bed_area = 0.0;
    double min_y = 1e9;
    for (const auto& v : mesh.verts) min_y = std::min(min_y, v.y);
    for (const auto& t : mesh.tris) {
        const Vec3& A = mesh.verts[t[0]];
        const Vec3& B = mesh.verts[t[1]];
        const Vec3& C = mesh.verts[t[2]];
        Vec3 cross = (B - A).cross(C - A);
        double area2 = cross.norm();
        if (area2 < 1e-16) continue;
        Vec3 n = cross / area2; // outward normal in body coords
        // Check if on build plate y = -b_clip (Z_print = 0)
        if (std::abs(A.y - min_y) < 1e-6 && std::abs(B.y - min_y) < 1e-6 && std::abs(C.y - min_y) < 1e-6 && n.y < -0.99) {
            bed_area += 0.5 * area2 * 1e6; // mm^2
            continue;
        }
        // In side-print coords, "up" is +y. Downward-facing triangles have n.y < 0.
        if (n.y < -1e-6) {
            double horiz = std::sqrt(n.x*n.x + n.z*n.z);
            double ovh_deg = std::atan2(-n.y, horiz) * 180.0 / M_PI;
            max_ovh = std::max(max_ovh, ovh_deg);
        }
    }
    res.max_ovh_deg = max_ovh;
    res.bed_area_mm2 = bed_area;
    return res;
}

// Full 6-DOF Rigid-Body Contact Simulator with optional Coulomb friction + patch spin/roll damping
struct SimResult {
    double t_reversal = -1.0;     // First zero crossing of spin (s)
    double n_initial = 0;         // rad/s
    double n_peak_reversed = 0;   // Peak reversed spin (rad/s)
    double total_rev_angle_deg = 0; // Total rotation in reversed direction (deg)
    double max_pitch_deg = 0;
    double max_roll_deg = 0;
    double min_N_ratio = 1.0;     // min(N / Mg)
    double energy_drift_rel = 0;  // for conservative verification
    std::vector<double> t_hist, spin_hist, yaw_hist, pitch_hist, roll_hist;
};

struct SimParams {
    bool conservative = false; // If true: pure no-slip, zero patch/roll dissipation
    double mu_s = 0.25;        // Static friction coeff (PLA on glass/smooth stone)
    double mu_k = 0.20;        // Kinetic friction coeff
    double patch_radius = 0.00035; // Hertzian spin-friction effective patch radius (0.35 mm)
    double roll_res = 0.00004;     // Rolling resistance arm (0.04 mm)
    double dt = 0.0002;
    double t_end = 6.0;
};

// Solve 3x3 linear system A x = b
bool solve3x3(double A[3][3], const double b[3], double x[3]) {
    double M[3][4];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) M[i][j] = A[i][j];
        M[i][3] = b[i];
    }
    for (int col = 0; col < 3; ++col) {
        int piv = col;
        for (int r = col + 1; r < 3; ++r)
            if (std::abs(M[r][col]) > std::abs(M[piv][col])) piv = r;
        if (std::abs(M[piv][col]) < 1e-18) return false;
        if (piv != col)
            for (int c = col; c < 4; ++c) std::swap(M[col][c], M[piv][c]);
        double d = M[col][col];
        for (int r = col + 1; r < 3; ++r) {
            double f = M[r][col] / d;
            for (int c = col; c < 4; ++c) M[r][c] -= f * M[col][c];
        }
    }
    for (int i = 2; i >= 0; --i) {
        double s = M[i][3];
        for (int j = i + 1; j < 3; ++j) s -= M[i][j] * x[j];
        x[i] = s / M[i][i];
    }
    return true;
}

SimResult runSimulation(const ShapeConfig& cfg, const ModelMesh& mesh, const RattlebackPhysics& phys,
                        double init_spin_rad_s, double init_pitch_deg, double init_roll_deg,
                        const SimParams& sp) {
    double Qb[2][2], Qt[2][2];
    getQuadMatrices(cfg, Qb, Qt);
    double invQb_det = Qb[0][0]*Qb[1][1] - Qb[0][1]*Qb[1][0];
    double invQb[2][2] = {
        { Qb[1][1]/invQb_det, -Qb[0][1]/invQb_det},
        {-Qb[1][0]/invQb_det,  Qb[0][0]/invQb_det}
    };

    double M = mesh.mass;
    double g = 9.81;
    Mat3 I_body = mesh.inertia_G;
    Mat3 I_body_inv = I_body.inverse();

    // Initial orientation: start from equilibrium frame (z_eq down, world Z up),
    // then apply small pitch/roll perturbations in world frame!
    Vec3 z_eq = -(mesh.com - phys.P0_body).normalized();
    Vec3 x_eq = (Vec3{1,0,0} - z_eq * z_eq.x).normalized();
    Vec3 y_eq = z_eq.cross(x_eq);
    // R_eq0 maps body -> world at equilibrium (x_eq -> X_w, y_eq -> Y_w, -z_eq -> Z_w)
    Mat3 R0;
    R0.m[0][0] = x_eq.x; R0.m[0][1] = x_eq.y; R0.m[0][2] = x_eq.z;
    R0.m[1][0] = y_eq.x; R0.m[1][1] = y_eq.y; R0.m[1][2] = y_eq.z;
    R0.m[2][0] = -z_eq.x; R0.m[2][1] = -z_eq.y; R0.m[2][2] = -z_eq.z;
    // Wait: check det(R0): x_eq x y_eq = z_eq, so row2 = -z_eq gives det=-1!
    // Make R0 proper rotation (det=+1): row0 = x_eq, row1 = -y_eq, row2 = -z_eq! (since x_eq x (-y_eq) = -z_eq)
    R0.m[1][0] = -y_eq.x; R0.m[1][1] = -y_eq.y; R0.m[1][2] = -y_eq.z;

    // Extract initial quaternion from R0, then apply small tilt around world X and Y
    auto matToQuat = [](const Mat3& R) -> Quat {
        double tr = R.m[0][0] + R.m[1][1] + R.m[2][2];
        Quat q;
        if (tr > 0) {
            double s = std::sqrt(tr + 1.0) * 2;
            q.w = 0.25 * s;
            q.x = (R.m[2][1] - R.m[1][2]) / s;
            q.y = (R.m[0][2] - R.m[2][0]) / s;
            q.z = (R.m[1][0] - R.m[0][1]) / s;
        } else if (R.m[0][0] > R.m[1][1] && R.m[0][0] > R.m[2][2]) {
            double s = std::sqrt(1.0 + R.m[0][0] - R.m[1][1] - R.m[2][2]) * 2;
            q.w = (R.m[2][1] - R.m[1][2]) / s;
            q.x = 0.25 * s;
            q.y = (R.m[0][1] + R.m[1][0]) / s;
            q.z = (R.m[0][2] + R.m[2][0]) / s;
        } else if (R.m[1][1] > R.m[2][2]) {
            double s = std::sqrt(1.0 + R.m[1][1] - R.m[0][0] - R.m[2][2]) * 2;
            q.w = (R.m[0][2] - R.m[2][0]) / s;
            q.x = (R.m[0][1] + R.m[1][0]) / s;
            q.y = 0.25 * s;
            q.z = (R.m[1][2] + R.m[2][1]) / s;
        } else {
            double s = std::sqrt(1.0 + R.m[2][2] - R.m[0][0] - R.m[1][1]) * 2;
            q.w = (R.m[1][0] - R.m[0][1]) / s;
            q.x = (R.m[0][2] + R.m[2][0]) / s;
            q.y = (R.m[1][2] + R.m[2][1]) / s;
            q.z = 0.25 * s;
        }
        return q.normalized();
    };
    auto mulQ = [](const Quat& a, const Quat& b) -> Quat {
        return {
            a.w*b.w - a.x*b.x - a.y*b.y - a.z*b.z,
            a.w*b.x + a.x*b.w + a.y*b.z - a.z*b.y,
            a.w*b.y - a.x*b.z + a.y*b.w + a.z*b.x,
            a.w*b.z + a.x*b.y - a.y*b.x + a.z*b.w
        };
    };

    Quat q = matToQuat(R0);
    q = mulQ(Quat::fromAxisAngle({0, 1, 0}, init_pitch_deg * M_PI / 180.0), q);
    q = mulQ(Quat::fromAxisAngle({1, 0, 0}, init_roll_deg  * M_PI / 180.0), q).normalized();

    Vec3 w_world{0, 0, init_spin_rad_s};
    auto contactInBody = [&](const Vec3& u_b, double& cx, double& cy, double& cz) {
        // -grad z_bot = (u_x/u_z, u_y/u_z) => Qb * [x, y]^T = [-u_x/u_z, -u_y/u_z]^T
        double rx = -u_b.x / u_b.z;
        double ry = -u_b.y / u_b.z;
        cx = invQb[0][0]*rx + invQb[0][1]*ry;
        cy = invQb[1][0]*rx + invQb[1][1]*ry;
        cz = evalBot(cfg, Qb, cx, cy);
    };

    // Initial COM world velocity so initial contact slip = 0
    Mat3 R_init = q.toMat3();
    Vec3 u_b0 = R_init.transpose() * Vec3{0, 0, 1};
    double cx0, cy0, cz0;
    contactInBody(u_b0, cx0, cy0, cz0);
    Vec3 r_w0 = R_init * (Vec3{cx0, cy0, cz0} - mesh.com);
    Vec3 v_G = -w_world.cross(r_w0);
    double z_G0 = -r_w0.z;

    struct State {
        Quat q;
        Vec3 w_w; // world angular velocity
        Vec3 v_G; // world COM velocity
    };

    struct Deriv {
        Quat dq;
        Vec3 dw_w;
        Vec3 dv_G;
        double N_ratio = 1.0;
    };

    auto evalDeriv = [&](const State& st) -> Deriv {
        Quat qn = st.q.normalized();
        Mat3 R = qn.toMat3();
        Mat3 Rt = R.transpose();
        Vec3 u_b = Rt * Vec3{0, 0, 1};
        double cx, cy, cz;
        contactInBody(u_b, cx, cy, cz);
        Vec3 r_b = Vec3{cx, cy, cz} - mesh.com;
        Vec3 r_w = R * r_b;

        Vec3 w_b = Rt * st.w_w;
        Vec3 du_b = u_b.cross(w_b);
        double drx = -(du_b.x * u_b.z - u_b.x * du_b.z) / (u_b.z * u_b.z);
        double dry = -(du_b.y * u_b.z - u_b.y * du_b.z) / (u_b.z * u_b.z);
        double dcx = invQb[0][0]*drx + invQb[0][1]*dry;
        double dcy = invQb[1][0]*drx + invQb[1][1]*dry;
        double gx = Qb[0][0]*cx + Qb[0][1]*cy;
        double gy = Qb[1][0]*cx + Qb[1][1]*cy;
        double dcz = gx*dcx + gy*dcy;
        Vec3 dr_w = R * Vec3{dcx, dcy, dcz};

        Mat3 Iw = R * I_body * Rt;
        Mat3 Iw_inv = R * I_body_inv * Rt;
        Vec3 gyro = st.w_w.cross(Iw * st.w_w); // to subtract on RHS: Iw dw/dt = tau - gyro

        // Patch / rolling dissipation torque estimate using N ~ Mg (refined iteratively if needed)
        auto getPatchTorque = [&](double N_val) -> Vec3 {
            if (sp.conservative) return {0, 0, 0};
            Vec3 tau{0, 0, 0};
            // Spin drilling friction torque around Z
            double wz = st.w_w.z;
            tau.z = - (2.0 / 3.0) * sp.mu_k * std::max(0.0, N_val) * sp.patch_radius * std::tanh(wz / 0.15);
            // Rolling resistance opposing horizontal angular velocity
            double wxy = std::sqrt(st.w_w.x*st.w_w.x + st.w_w.y*st.w_w.y);
            if (wxy > 1e-9) {
                double s_r = std::tanh(wxy / 0.15);
                tau.x = -sp.roll_res * std::max(0.0, N_val) * s_r * (st.w_w.x / wxy);
                tau.y = -sp.roll_res * std::max(0.0, N_val) * s_r * (st.w_w.y / wxy);
            }
            return tau;
        };

        // Cross matrix [r_w]x
        auto crossMat = [](const Vec3& r) -> Mat3 {
            Mat3 C;
            C.m[0][1] = -r.z; C.m[0][2] =  r.y;
            C.m[1][0] =  r.z; C.m[1][2] = -r.x;
            C.m[2][0] = -r.y; C.m[2][1] =  r.x;
            return C;
        };
        Mat3 Rx = crossMat(r_w);
        // Acceleration of contact point C:
        // a_C = F/M - g*Z + dw_w x r_w + w_w x (w_w x r_w + dr_w)
        // where dw_w = Iw_inv * (r_w x F + tau_p - gyro)
        // Notice dw_w x r_w = -Rx * Iw_inv * (Rx * F + tau_p - gyro)
        Mat3 K_force = (Rx * Iw_inv * Rx); // note (-Rx * Iw_inv * Rx) is negative semi-definite!
        // Wait: check sign! Rx * F = r_w x F, and dw_w x r_w = - r_w x dw_w = -Rx * dw_w!
        // So A_C = ( (1/M)*I - Rx * Iw_inv * Rx ) * F + bias
        Mat3 A_mat;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                A_mat.m[i][j] = (i == j ? 1.0/M : 0.0) - K_force.m[i][j];

        Vec3 v_slip = st.v_G + st.w_w.cross(r_w);
        double v_slip_xy = std::sqrt(v_slip.x*v_slip.x + v_slip.y*v_slip.y);
        Vec3 kin_bias = Vec3{0, 0, -g} + st.w_w.cross(st.w_w.cross(r_w) + dr_w);

        Vec3 F{0, 0, M * g};
        for (int pass = 0; pass < 2; ++pass) {
            Vec3 tau_p = getPatchTorque(F.z);
            Vec3 b_vec = -(kin_bias - Rx * (Iw_inv * (tau_p - gyro)));
            bool try_stick = sp.conservative || (v_slip_xy < 1e-4);
            if (try_stick) {
                double A3[3][3], b3[3], f3[3];
                for (int i = 0; i < 3; ++i) {
                    b3[i] = (&b_vec.x)[i];
                    for (int j = 0; j < 3; ++j) A3[i][j] = A_mat.m[i][j];
                }
                solve3x3(A3, b3, f3);
                F = {f3[0], f3[1], f3[2]};
                double ft = std::sqrt(F.x*F.x + F.y*F.y);
                if (!sp.conservative && F.z > 0 && ft > sp.mu_s * F.z) {
                    try_stick = false;
                }
            }
            if (!try_stick) {
                Vec3 dir_xy;
                if (v_slip_xy >= 1e-6) {
                    dir_xy = {-v_slip.x / v_slip_xy, -v_slip.y / v_slip_xy, 0.0};
                } else {
                    double ft = std::sqrt(F.x*F.x + F.y*F.y);
                    dir_xy = (ft > 1e-12) ? Vec3{F.x/ft, F.y/ft, 0.0} : Vec3{0, 0, 0};
                }
                // F = (mu_k * dir_xy.x, mu_k * dir_xy.y, 1) * N
                double denom_N = A_mat.m[2][0]*sp.mu_k*dir_xy.x + A_mat.m[2][1]*sp.mu_k*dir_xy.y + A_mat.m[2][2];
                double N_val = b_vec.z / denom_N;
                F = {sp.mu_k * dir_xy.x * N_val, sp.mu_k * dir_xy.y * N_val, N_val};
            }
        }

        Vec3 tau_p = getPatchTorque(F.z);
        Vec3 dw_w = Iw_inv * (r_w.cross(F) + tau_p - gyro);
        Vec3 dv_G = F / M - Vec3{0, 0, g};

        // Quaternion derivative: dq = 0.5 * (0, w_w) * q
        Quat wq{0.0, st.w_w.x, st.w_w.y, st.w_w.z};
        Quat dq = mulQ(wq, qn);
        dq.w *= 0.5; dq.x *= 0.5; dq.y *= 0.5; dq.z *= 0.5;
        return {dq, dw_w, dv_G, F.z / (M * g)};
    };

    State st{q, w_world, v_G};
    SimResult res;
    res.n_initial = init_spin_rad_s;
    double E0 = 0;
    double yaw_accum = 0.0;
    double prev_spin = init_spin_rad_s;
    double yaw_at_rev = 0.0;
    double dt = sp.dt;
    int steps = (int)(sp.t_end / dt);
    int sample_every = std::max(1, (int)(0.01 / dt));

    for (int step = 0; step <= steps; ++step) {
        double t = step * dt;
        Mat3 R = st.q.normalized().toMat3();
        Mat3 Iw = R * I_body * R.transpose();
        Vec3 u_b = R.transpose() * Vec3{0, 0, 1};
        double cx, cy, cz;
        contactInBody(u_b, cx, cy, cz);
        Vec3 r_w = R * (Vec3{cx, cy, cz} - mesh.com);
        double z_G = -r_w.z;
        double E = 0.5 * M * st.v_G.norm2() + 0.5 * st.w_w.dot(Iw * st.w_w) + M * g * z_G;
        if (step == 0) E0 = E;
        res.energy_drift_rel = std::max(res.energy_drift_rel, std::abs(E - E0) / std::max(1e-12, E0));

        double spin = st.w_w.z;
        yaw_accum += spin * dt;

        // Measure pitch/roll angles of the equilibrium body frame
        Vec3 b_up = R * (-z_eq);
        Vec3 b_long = R * x_eq;
        Vec3 b_lat  = R * y_eq;
        double pitch = std::asin(std::clamp(b_long.z, -1.0, 1.0)) * 180.0 / M_PI;
        double roll  = std::asin(std::clamp(b_lat.z,  -1.0, 1.0)) * 180.0 / M_PI;
        res.max_pitch_deg = std::max(res.max_pitch_deg, std::abs(pitch));
        res.max_roll_deg  = std::max(res.max_roll_deg,  std::abs(roll));

        if (res.t_reversal < 0 && step > 5 && ((init_spin_rad_s > 0 && spin <= 0) || (init_spin_rad_s < 0 && spin >= 0))) {
            res.t_reversal = t;
            yaw_at_rev = yaw_accum;
        }
        if (res.t_reversal >= 0) {
            if (init_spin_rad_s > 0) {
                res.n_peak_reversed = std::min(res.n_peak_reversed, spin);
                res.total_rev_angle_deg = std::max(res.total_rev_angle_deg, -(yaw_accum - yaw_at_rev) * 180.0 / M_PI);
            } else {
                res.n_peak_reversed = std::max(res.n_peak_reversed, spin);
                res.total_rev_angle_deg = std::max(res.total_rev_angle_deg, (yaw_accum - yaw_at_rev) * 180.0 / M_PI);
            }
        }
        // Also handle tap-from-rest (init_spin == 0)
        if (std::abs(init_spin_rad_s) < 1e-6) {
            if (std::abs(spin) > std::abs(res.n_peak_reversed)) res.n_peak_reversed = spin;
            res.total_rev_angle_deg = yaw_accum * 180.0 / M_PI;
        }

        if (step % sample_every == 0) {
            res.t_hist.push_back(t);
            res.spin_hist.push_back(spin);
            res.yaw_hist.push_back(yaw_accum * 180.0 / M_PI);
            res.pitch_hist.push_back(pitch);
            res.roll_hist.push_back(roll);
        }

        if (step == steps) break;

        // RK4 step
        auto addState = [&](const State& a, const Deriv& k, double h) -> State {
            return {
                Quat{a.q.w + h*k.dq.w, a.q.x + h*k.dq.x, a.q.y + h*k.dq.y, a.q.z + h*k.dq.z}.normalized(),
                a.w_w + k.dw_w * h,
                a.v_G + k.dv_G * h
            };
        };
        Deriv k1 = evalDeriv(st);
        res.min_N_ratio = std::min(res.min_N_ratio, k1.N_ratio);
        Deriv k2 = evalDeriv(addState(st, k1, 0.5*dt));
        Deriv k3 = evalDeriv(addState(st, k2, 0.5*dt));
        Deriv k4 = evalDeriv(addState(st, k3, dt));

        st.q = Quat{
            st.q.w + (dt/6.0)*(k1.dq.w + 2*k2.dq.w + 2*k3.dq.w + k4.dq.w),
            st.q.x + (dt/6.0)*(k1.dq.x + 2*k2.dq.x + 2*k3.dq.x + k4.dq.x),
            st.q.y + (dt/6.0)*(k1.dq.y + 2*k2.dq.y + 2*k3.dq.y + k4.dq.y),
            st.q.z + (dt/6.0)*(k1.dq.z + 2*k2.dq.z + 2*k3.dq.z + k4.dq.z)
        }.normalized();
        st.w_w += (k1.dw_w + k2.dw_w*2.0 + k3.dw_w*2.0 + k4.dw_w) * (dt/6.0);
        st.v_G += (k1.dv_G + k2.dv_G*2.0 + k3.dv_G*2.0 + k4.dv_G) * (dt/6.0);

        // Enforce exact vertical contact velocity consistency on v_G.z and slight slip projection if conservative
        if (sp.conservative) {
            Mat3 R_new = st.q.toMat3();
            Vec3 u_new = R_new.transpose() * Vec3{0, 0, 1};
            double cxn, cyn, czn;
            contactInBody(u_new, cxn, cyn, czn);
            Vec3 rn = R_new * (Vec3{cxn, cyn, czn} - mesh.com);
            st.v_G = -st.w_w.cross(rn);
        } else {
            Mat3 R_new = st.q.toMat3();
            Vec3 u_new = R_new.transpose() * Vec3{0, 0, 1};
            double cxn, cyn, czn;
            contactInBody(u_new, cxn, cyn, czn);
            Vec3 rn = R_new * (Vec3{cxn, cyn, czn} - mesh.com);
            st.v_G.z = -(st.w_w.cross(rn)).z;
        }
    }
    return res;
}

void writeSTL(const std::string& path, const ModelMesh& mesh, bool side_print_orient, double b_clip) {
    // Side-print orientation: X_p = x, Y_p = z, Z_p = y + b_clip (flat side at Z_p = 0)
    // Wait: check handedness!
    // (x, y, z) -> (x, z, y) swaps two axes (det = -1)! So to keep det = +1 (right-handed, outward normals!),
    // rotate +90 deg around X: (x, y, z) -> (x, -z, y + b_clip)!
    // Let's check det: [1,0,0; 0,0,-1; 0,1,0] -> det = 1*(0 - (-1)) = +1!
    // And shift Z_p so min Z_p = 0.0!
    std::ofstream out(path, std::ios::binary);
    char header[80] = "100% Infill Homogeneous Rattleback - Zero Voids - Side-Printable";
    out.write(header, 80);
    uint32_t n_tri = (uint32_t)mesh.tris.size();
    out.write(reinterpret_cast<const char*>(&n_tri), 4);

    double min_y = 1e9;
    for (const auto& v : mesh.verts) min_y = std::min(min_y, v.y);

    auto xform = [&](const Vec3& v) -> Vec3 {
        if (!side_print_orient) return v * 1000.0; // mm
        return Vec3{v.x, -v.z, v.y - min_y} * 1000.0;
    };

    for (const auto& t : mesh.tris) {
        Vec3 a = xform(mesh.verts[t[0]]);
        Vec3 b = xform(mesh.verts[t[1]]);
        Vec3 c = xform(mesh.verts[t[2]]);
        Vec3 n = (b - a).cross(c - a).normalized();
        float data[12] = {
            (float)n.x, (float)n.y, (float)n.z,
            (float)a.x, (float)a.y, (float)a.z,
            (float)b.x, (float)b.y, (float)b.z,
            (float)c.x, (float)c.y, (float)c.z
        };
        out.write(reinterpret_cast<const char*>(data), 48);
        uint16_t attr = 0;
        out.write(reinterpret_cast<const char*>(&attr), 2);
    }
}

int main() {
    std::vector<ShapeConfig> candidates;

    // Candidate 1: Baseline Skewed-Bottom only (like LyraMaker / Co:Creation style, top_skew = 0)
    {
        ShapeConfig c;
        c.name = "A_SkewedBottom_Only";
        c.H = 0.015; c.rx_bot = 0.280; c.ry_bot = 0.018; c.bot_skew_deg = 8.0;
        c.rx_top = 0.450; c.ry_top = 0.045; c.top_skew_deg = 0.0;
        c.b_clip = 0.012; c.t_rim = 0.0;
        candidates.push_back(c);
    }
    // Candidate 2: Opposed Skew (Subtle Stealth Canoe: bottom +6 deg, top -14 deg)
    {
        ShapeConfig c;
        c.name = "B_OpposedSkew_Stealth";
        c.H = 0.0145; c.rx_bot = 0.260; c.ry_bot = 0.0185; c.bot_skew_deg = 6.0;
        c.rx_top = 0.260; c.ry_top = 0.025; c.top_skew_deg = -14.0;
        c.b_clip = 0.0125; c.t_rim = 0.0;
        candidates.push_back(c);
    }
    // Candidate 3: Pure-Keel + Twisted-Top (0 deg bottom keel, twisted top ridge)
    {
        ShapeConfig c;
        c.name = "C_PureKeel_TwistedDeck";
        c.H = 0.015; c.rx_bot = 0.250; c.ry_bot = 0.0185; c.bot_skew_deg = 0.0;
        c.rx_top = 0.220; c.ry_top = 0.022; c.top_skew_deg = -22.0;
        c.b_clip = 0.0125; c.t_rim = 0.0;
        candidates.push_back(c);
    }
    // Candidate 4: Sweep optimization over rx_bot, ry_bot, H, top_skew, bot_skew
    for (double h : {0.013, 0.015, 0.017}) {
        for (double ry : {0.017, 0.019, 0.022}) {
            for (double bskew : {4.0, 7.0, 10.0}) {
                for (double tskew : {-10.0, -18.0, -26.0}) {
                    ShapeConfig c;
                    std::ostringstream ss;
                    ss << "S_H" << int(h*1000) << "_ry" << int(ry*1000) << "_b" << int(bskew) << "_t" << int(-tskew);
                    c.name = ss.str();
                    c.H = h; c.rx_bot = 0.250; c.ry_bot = ry; c.bot_skew_deg = bskew;
                    c.rx_top = 0.230; c.ry_top = 0.024; c.top_skew_deg = tskew;
                    c.b_clip = 0.0125; c.t_rim = 0.0;
                    candidates.push_back(c);
                }
            }
        }
    }

    std::cout << std::fixed << std::setprecision(3);
    std::cout << "Name\tMass_g\ta_mm\ttheta\tphi\txi_deg\tmuB\tkapB\tKp\tKr\tovh_deg\tbed_mm2\t"
              << "E_drift\tRev_t_u\tRev_deg_u\tRev_t_s\tTap_deg\n";

    for (size_t idx = 0; idx < candidates.size(); ++idx) {
        const auto& c = candidates[idx];
        ModelMesh mesh = buildMesh(c, 120, 28);
        int oe = 0, nme = 0;
        bool wt = checkWatertight(mesh, oe, nme);
        RattlebackPhysics ph = analyzeDesign(c, mesh);
        if (!wt || ph.theta >= 0.96 || ph.mu_bondi <= 0 || ph.max_ovh_deg > 46.0) {
            if (idx < 3) {
                std::cout << c.name << "\tFILTERED(wt=" << wt << ",theta=" << ph.theta
                          << ",muB=" << ph.mu_bondi << ",ovh=" << ph.max_ovh_deg << ")\n";
            }
            continue;
        }

        // Conservative energy-conservation check on first valid model
        double edrift = 0.0;
        if (idx < 3) {
            SimParams sp_cons; sp_cons.conservative = true; sp_cons.t_end = 2.0; sp_cons.dt = 0.0002;
            auto sc = runSimulation(c, mesh, ph, -8.0, 0.3, 0.2, sp_cons);
            edrift = sc.energy_drift_rel;
        }

        // Realistic dissipative simulation (PLA on clean glass/countertop: mu_s=0.25, mu_k=0.20)
        SimParams sp; sp.conservative = false; sp.t_end = 5.0; sp.dt = 0.00025;
        // Spin in BOTH directions at 12 rad/s (~2 turns/s)
        auto sim_pos = runSimulation(c, mesh, ph, +12.0, 0.4, 0.2, sp);
        auto sim_neg = runSimulation(c, mesh, ph, -12.0, 0.4, 0.2, sp);
        // Tap test from rest (3 deg pitch tap)
        auto sim_tap = runSimulation(c, mesh, ph, 0.0, 4.0, 0.0, sp);

        // Identify which direction reversed faster
        double rev_t_u = (sim_pos.t_reversal > 0 && (sim_neg.t_reversal < 0 || sim_pos.t_reversal < sim_neg.t_reversal))
                         ? sim_pos.t_reversal : sim_neg.t_reversal;
        double rev_deg_u = (sim_pos.t_reversal > 0 && (sim_neg.t_reversal < 0 || sim_pos.t_reversal < sim_neg.t_reversal))
                           ? sim_pos.total_rev_angle_deg : sim_neg.total_rev_angle_deg;
        double rev_t_s = (sim_pos.t_reversal > 0 && sim_neg.t_reversal > 0)
                         ? std::max(sim_pos.t_reversal, sim_neg.t_reversal) : -1.0;

        if (idx < 3 || rev_deg_u > 300.0) {
            std::cout << c.name << "\t"
                      << mesh.mass*1000.0 << "\t"
                      << ph.a*1000.0 << "\t"
                      << ph.theta << "\t" << ph.phi << "\t"
                      << ph.xi_deg << "\t" << ph.mu_bondi << "\t" << ph.kappa_bondi << "\t"
                      << ph.Kp << "\t" << ph.Kr << "\t"
                      << ph.max_ovh_deg << "\t" << ph.bed_area_mm2 << "\t"
                      << std::scientific << std::setprecision(2) << edrift << std::fixed << std::setprecision(3) << "\t"
                      << rev_t_u << "\t" << rev_deg_u << "\t" << rev_t_s << "\t"
                      << std::abs(sim_tap.total_rev_angle_deg) << "\n";
        }
    }
    return 0;
}
