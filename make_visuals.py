import csv
import math
import os
import struct
from PIL import Image, ImageDraw, ImageFont

ART_DIR = "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/2eb9637b-b9cc-42ca-805b-5f6519ab7825"
WORK_DIR = "/home/antigravity/rattleback"

def load_font(size=16, bold=False):
    candidates = [
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
    ]
    for p in candidates:
        if os.path.exists(p):
            return ImageFont.truetype(p, size)
    return ImageFont.load_default()

def read_stl_binary(path):
    tris = []
    with open(path, "rb") as f:
        f.read(80)
        n = struct.unpack("<I", f.read(4))[0]
        for _ in range(n):
            data = struct.unpack("<12fH", f.read(50))
            nx, ny, nz = data[0:3]
            a = data[3:6]
            b = data[6:9]
            c = data[9:12]
            tris.append(((nx, ny, nz), a, b, c))
    return tris

def sub(a, b): return (a[0]-b[0], a[1]-b[1], a[2]-b[2])
def cross(a, b): return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
def dot(a, b): return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]
def norm(a):
    l = math.sqrt(dot(a, a))
    return (a[0]/l, a[1]/l, a[2]/l) if l > 1e-12 else (0.0, 0.0, 1.0)

def rot_x(v, ang):
    c, s = math.cos(ang), math.sin(ang)
    return (v[0], c*v[1]-s*v[2], s*v[1]+c*v[2])
def rot_y(v, ang):
    c, s = math.cos(ang), math.sin(ang)
    return (c*v[0]+s*v[2], v[1], -s*v[0]+c*v[2])
def rot_z(v, ang):
    c, s = math.cos(ang), math.sin(ang)
    return (c*v[0]-s*v[1], s*v[0]+c*v[1], v[2])

def render_mesh_panel(img, tris, bbox_px, yaw_deg, pitch_deg, roll_deg, color_mode="solid", title="", subtitle=""):
    x0, y0, x1, y1 = bbox_px
    w, h = x1 - x0, y1 - y0
    zbuf = [[-1e18]*w for _ in range(h)]
    draw = ImageDraw.Draw(img)
    draw.rectangle([x0, y0, x1-1, y1-1], fill=(248, 250, 252), outline=(215, 222, 232), width=2)

    # Transform vertices
    yr, pr, rr = math.radians(yaw_deg), math.radians(pitch_deg), math.radians(roll_deg)
    # Compute center of mesh
    xs, ys, zs = [], [], []
    for _, a, b, c in tris[::10]:
        for p in (a, b, c):
            xs.append(p[0]); ys.append(p[1]); zs.append(p[2])
    cx = 0.5*(min(xs)+max(xs))
    cy = 0.5*(min(ys)+max(ys))
    cz = 0.5*(min(zs)+max(zs))

    def xf(p):
        q = (p[0]-cx, p[1]-cy, p[2]-cz)
        q = rot_z(q, yr)
        q = rot_x(q, pr)
        q = rot_y(q, rr)
        return q

    proj_tris = []
    min_px, max_px = 1e9, -1e9
    min_py, max_py = 1e9, -1e9
    for n, a, b, c in tris:
        ta, tb, tc = xf(a), xf(b), xf(c)
        tn = norm(cross(sub(tb, ta), sub(tc, ta)))
        if tn[2] <= 0.0:
            continue # backface cull (view from +Z)
        for p in (ta, tb, tc):
            min_px = min(min_px, p[0]); max_px = max(max_px, p[0])
            min_py = min(min_py, p[1]); max_py = max(max_py, p[1])
        proj_tris.append((n, ta, tb, tc, tn))

    span = max(max_px - min_px, max_py - min_py, 1e-6)
    pad = 45
    scale = min((w - 2*pad) / (max_px - min_px + 1e-6), (h - 2*pad - 30) / (max_py - min_py + 1e-6))
    ox = x0 + w * 0.5 - 0.5*(min_px + max_px)*scale
    oy = y0 + h * 0.55 + 0.5*(min_py + max_py)*scale

    light = norm((0.4, 0.5, 0.8))
    pix = img.load()

    for n_orig, ta, tb, tc, tn in proj_tris:
        # Screen coords
        sx0, sy0 = ox + ta[0]*scale, oy - ta[1]*scale
        sx1, sy1 = ox + tb[0]*scale, oy - tb[1]*scale
        sx2, sy2 = ox + tc[0]*scale, oy - tc[1]*scale

        if color_mode == "overhang":
            # In side-print STL, build plate normal is +Z_orig (n_orig[2])
            if n_orig[2] < -0.98:
                base = (34, 197, 94) # flat bed contact pad (green)
            elif n_orig[2] < -1e-4:
                horiz = math.sqrt(n_orig[0]**2 + n_orig[1]**2)
                ang = math.degrees(math.atan2(-n_orig[2], horiz))
                t = min(1.0, ang / 45.0)
                # Blue (0 deg) -> Amber (40 deg) -> Red (45+ deg)
                base = (int(40 + 205*t), int(130 + 60*(1-abs(2*t-1))), int(230*(1-t) + 40*t))
            else:
                base = (100, 149, 237)
        else:
            base = (45, 115, 190)

        diff = max(0.0, dot(tn, light))
        shade = 0.35 + 0.65 * diff
        col = (min(255, int(base[0]*shade)), min(255, int(base[1]*shade)), min(255, int(base[2]*shade)))

        ix0 = max(x0+2, int(math.floor(min(sx0, sx1, sx2))))
        ix1 = min(x1-3, int(math.ceil(max(sx0, sx1, sx2))))
        iy0 = max(y0+2, int(math.floor(min(sy0, sy1, sy2))))
        iy1 = min(y1-3, int(math.ceil(max(sy0, sy1, sy2))))
        denom = (sy1 - sy2)*(sx0 - sx2) + (sx2 - sx1)*(sy0 - sy2)
        if abs(denom) < 1e-8:
            continue
        invd = 1.0 / denom
        for py in range(iy0, iy1+1):
            for px in range(ix0, ix1+1):
                w0 = ((sy1 - sy2)*(px + 0.5 - sx2) + (sx2 - sx1)*(py + 0.5 - sy2)) * invd
                w1 = ((sy2 - sy0)*(px + 0.5 - sx2) + (sx0 - sx2)*(py + 0.5 - sy2)) * invd
                w2 = 1.0 - w0 - w1
                if w0 >= -1e-4 and w1 >= -1e-4 and w2 >= -1e-4:
                    zval = w0*ta[2] + w1*tb[2] + w2*tc[2]
                    if zval > zbuf[py-y0][px-x0]:
                        zbuf[py-y0][px-x0] = zval
                        pix[px, py] = col

    f_title = load_font(19, bold=True)
    f_sub = load_font(14, bold=False)
    draw.text((x0+16, y0+12), title, fill=(15, 23, 42), font=f_title)
    if subtitle:
        draw.text((x0+16, y0+36), subtitle, fill=(71, 85, 105), font=f_sub)

def draw_geometry_sheet():
    stl_path = os.path.join(WORK_DIR, "rattleback_pure_keel_sideprint_cw_pref.stl")
    tris = read_stl_binary(stl_path)

    W, H = 1400, 920
    img = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(img)
    f_h1 = load_font(25, bold=True)
    f_sub = load_font(14, bold=False)
    f_sm = load_font(13, bold=False)

    draw.text((30, 18), "100%-Infill Homogeneous Rattleback (Pure-Keel Twisted-Deck Design)", fill=(15, 23, 42), font=f_h1)
    draw.text((30, 52), "124.6 x 21.2 x 17.5 mm  |  33.3 g solid PLA  |  Watertight genus-0 (Euler chi = 2, zero voids)  |  Side-printed (max overhang = 39.5 deg)",
              fill=(71, 85, 105), font=f_sub)

    # Panel 1 (top-left): Side-Print Build Plate Orientation (overhang color map)
    render_mesh_panel(img, tris, (30, 90, 685, 480), yaw_deg=-25, pitch_deg=-65, roll_deg=15,
                      color_mode="overhang",
                      title="1. Side-Print Orientation (As Exported in STL)",
                      subtitle="Green = 761 mm2 flat bed rail (Z=0) | Max overhang = 39.5 deg")

    lx, ly = 45, 432
    draw.rectangle([lx, ly, lx+14, ly+14], fill=(34, 197, 94))
    draw.text((lx+20, ly-1), "Flat bed pad (Z=0)", fill=(30, 41, 59), font=f_sm)
    draw.rectangle([lx+155, ly, lx+169, ly+14], fill=(100, 149, 237))
    draw.text((lx+175, ly-1), "Upward / vertical face", fill=(30, 41, 59), font=f_sm)
    draw.rectangle([lx+335, ly, lx+349, ly+14], fill=(220, 155, 65))
    draw.text((lx+355, ly-1), "Overhang <= 39.5 deg (no supports)", fill=(30, 41, 59), font=f_sm)

    # Panel 2 (top-right): Upright Isometric View
    render_mesh_panel(img, tris, (715, 90, 1370, 480), yaw_deg=25, pitch_deg=125, roll_deg=-15,
                      color_mode="solid",
                      title="2. Upright Isometric View (Resting Pose)",
                      subtitle="Symmetric 0 deg rolling keel beneath a -8.5 deg cambered deck")

    # Panel 3 (bottom-left): Top-Down Chirality & Principal Axes
    px0, py0, px1, py1 = 30, 505, 685, 890
    draw.rectangle([px0, py0, px1-1, py1-1], fill=(248, 250, 252), outline=(215, 222, 232), width=2)
    draw.text((px0+16, py0+12), "3. Top-Down Chirality & Axis Skew (xi = -1.92 deg)", fill=(15, 23, 42), font=load_font(18, True))
    draw.text((px0+16, py0+36), "0 deg bottom keel vs -1.92 deg inertia axis (from -8.5 deg top deck)", fill=(71, 85, 105), font=f_sub)

    cx, cy = (px0+px1)//2, (py0+py1)//2 + 12
    sc = 4.2
    Qb00, Qb11 = 1.0/300.0, 1.0/13.5
    th_t = math.radians(-8.5)
    ct, st = math.cos(th_t), math.sin(th_t)
    kxt, kyt = 1.0/276.0, 1.0/20.0
    Qt00 = ct*ct*kxt + st*st*kyt
    Qt01 = ct*st*(kxt - kyt)
    Qt11 = st*st*kxt + ct*ct*kyt
    Qs00, Qs01, Qs11 = Qb00+Qt00, Qt01, Qb11+Qt11
    H_mm = 17.5
    x_clip = 0.94 * math.sqrt(2*H_mm / Qs00)
    b_clip = 10.6

    pix = img.load()
    for py_i in range(py0+68, py1-85):
        ym = -(py_i - cy) / sc
        if abs(ym) > b_clip: continue
        for px_i in range(px0+20, px1-20):
            xm = (px_i - cx) / sc
            if abs(xm) > x_clip: continue
            zb = 0.5*(Qb00*xm*xm + Qb11*ym*ym)
            zt = H_mm - 0.5*(Qt00*xm*xm + 2*Qt01*xm*ym + Qt11*ym*ym)
            thick = zt - zb
            if thick >= 0:
                u = min(1.0, thick / H_mm)
                r = int(215 - 155*u)
                g = int(235 - 110*u)
                b = int(250 - 50*u)
                pix[px_i, py_i] = (r, g, b)

    draw.line([cx - int(65*sc), cy, cx + int(65*sc), cy], fill=(16, 185, 129), width=3)
    dx_t, dy_t = 63*sc*math.cos(math.radians(-8.5)), -63*sc*math.sin(math.radians(-8.5))
    draw.line([cx - dx_t, cy - dy_t, cx + dx_t, cy + dy_t], fill=(147, 51, 234), width=2)
    dxi, dyi = 65*sc*math.cos(math.radians(-1.92)), -65*sc*math.sin(math.radians(-1.92))
    draw.line([cx - dxi, cy - dyi, cx + dxi, cy + dyi], fill=(234, 88, 12), width=3)

    draw.arc([cx-22, cy-22, cx+22, cy+22], start=30, end=300, fill=(15, 23, 42), width=3)
    draw.polygon([(cx+18, cy+11), (cx+28, cy+15), (cx+14, cy+23)], fill=(15, 23, 42))

    draw.text((px0+20, py1-70), "Green: Bottom keel axis (0.00 deg)   |   Orange: Inertia axis (-1.92 deg)", fill=(30, 41, 59), font=f_sm)
    draw.text((px0+20, py1-48), "Purple: Upper deck twist (-8.5 deg)   |   Shading: Solid PLA (2.0 to 17.5 mm)", fill=(30, 41, 59), font=f_sm)
    draw.text((px0+20, py1-26), "Spins cleanly CW (Kr=0.078); reverses 3.00 turns when spun CCW", fill=(30, 41, 59), font=f_sm)

    # Panel 4 (bottom-right): Cross-sections
    qx0, qy0, qx1, qy1 = 715, 505, 1370, 890
    draw.rectangle([qx0, qy0, qx1-1, qy1-1], fill=(248, 250, 252), outline=(215, 222, 232), width=2)
    draw.text((qx0+16, qy0+12), "4. Cross-Sections Along Length (Uniform 100% Solid)", fill=(15, 23, 42), font=load_font(18, True))
    draw.text((qx0+16, qy0+36), "Deck tilts opposite at x = +-35 mm while keel stays 0 deg symmetric", fill=(71, 85, 105), font=f_sub)

    sec_specs = [(-35.0, (234, 88, 12)), (0.0, (37, 99, 235)), (+35.0, (16, 185, 129))]
    scx, scy = (qx0+qx1)//2 - 30, (qy0+qy1)//2 + 88
    s_mm = 11.2
    draw.line([scx - 165, scy, scx + 165, scy], fill=(100, 116, 139), width=2)
    draw.text((scx + 172, scy - 8), "Table (z=0)", fill=(100, 116, 139), font=f_sm)

    for xm, col in sec_specs:
        A = 0.5*Qs11; B = Qs01*xm; C = 0.5*Qs00*xm*xm - H_mm
        disc = B*B - 4*A*C
        if disc <= 0: continue
        y1_r = max(-b_clip, (-B - math.sqrt(disc))/(2*A))
        y2_r = min(+b_clip, (-B + math.sqrt(disc))/(2*A))
        pts_bot, pts_top = [], []
        N = 80
        for i in range(N+1):
            ym = y1_r + (y2_r - y1_r)*i/N
            zb = 0.5*(Qb00*xm*xm + Qb11*ym*ym)
            zt = H_mm - 0.5*(Qt00*xm*xm + 2*Qt01*xm*ym + Qt11*ym*ym)
            pts_bot.append((scx + ym*s_mm, scy - zb*s_mm))
            pts_top.append((scx + ym*s_mm, scy - zt*s_mm))
        poly = pts_bot + list(reversed(pts_top))
        draw.line(poly + [poly[0]], fill=col, width=3)

    # At x=0, y=-10.6 mm: zb=4.16 mm, zt=14.69 mm -> 10.53 mm flat bed wall
    draw.line([scx - b_clip*s_mm, scy - 4.16*s_mm, scx - b_clip*s_mm, scy - 14.69*s_mm], fill=(22, 163, 74), width=5)
    draw.text((qx0+20, qy1-92), "Green vertical bar (left): Side-print bed rail (10.5 mm tall at x=0, 761 mm2 total)", fill=(22, 163, 74), font=f_sm)
    draw.text((qx0+20, qy1-70), "Blue: x = 0 mm   |   Orange: x = -35 mm (-y skew)   |   Teal: x = +35 mm (+y skew)", fill=(30, 41, 59), font=f_sm)
    draw.text((qx0+20, qy1-48), "Center of mass stays strictly at (x=0, y=0, z=8.77 mm) -> 0.00 deg resting tilt!", fill=(30, 41, 59), font=f_sm)
    draw.text((qx0+20, qy1-26), "Bottom keel is identical & smooth across both sides; zero voids, weights, or supports.", fill=(30, 41, 59), font=f_sm)

    out_path = os.path.join(ART_DIR, "rattleback_geometry_verification.png")
    img.save(out_path)
    print("Saved", out_path)

def load_csv(path):
    rows = []
    with open(path) as f:
        r = csv.DictReader(f)
        for row in r:
            rows.append({k: float(v) for k, v in row.items()})
    return rows

def draw_plot_panel(draw, box, curves, title, ylabel, ylim, legend_loc="top_right", zero_line=True):
    x0, y0, x1, y1 = box
    draw.rectangle([x0, y0, x1, y1], fill=(248, 250, 252), outline=(203, 213, 225), width=2)
    f_t = load_font(17, True)
    f_ax = load_font(13, False)
    draw.text((x0+14, y0+10), title, fill=(15, 23, 42), font=f_t)

    px0, py0, px1, py1 = x0 + 68, y0 + 44, x1 - 22, y1 - 40
    draw.rectangle([px0, py0, px1, py1], fill=(255, 255, 255), outline=(203, 213, 225), width=1)

    tmin, tmax = 0.0, 7.0
    ymin, ymax = ylim

    def to_px(t, v):
        x = px0 + (t - tmin)/(tmax - tmin) * (px1 - px0)
        y = py1 - (v - ymin)/(ymax - ymin) * (py1 - py0)
        return x, y

    for tv in range(0, 8):
        gx, _ = to_px(tv, ymin)
        draw.line([gx, py0, gx, py1], fill=(241, 245, 249), width=1)
        draw.text((gx-8, py1+6), f"{tv}s", fill=(71, 85, 105), font=f_ax)

    step_y = (ymax - ymin) / 4.0
    for k in range(5):
        yv = ymin + k * step_y
        _, gy = to_px(0, yv)
        draw.line([px0, gy, px1, gy], fill=(241, 245, 249), width=1)
        lbl = f"{yv:.0f}" if abs(step_y) >= 10 else f"{yv:.1f}"
        draw.text((x0+10, gy-8), lbl, fill=(71, 85, 105), font=f_ax)

    if zero_line and ymin < 0 < ymax:
        _, zy = to_px(0, 0)
        draw.line([px0, zy, px1, zy], fill=(148, 163, 184), width=2)

    draw.text((x0+10, py0-18), ylabel, fill=(51, 65, 85), font=f_ax)

    for rows, key, col, width, label in curves:
        pts = [to_px(r["t_s"], max(ymin, min(ymax, r[key]))) for r in rows if r["t_s"] <= tmax + 1e-9]
        draw.line(pts, fill=col, width=width)

    # Boxed legend measured against actual text width so zero clipping ever occurs
    max_tw = max(draw.textlength(lbl, font=f_ax) for _, _, _, _, lbl in curves)
    box_w = int(math.ceil(max_tw)) + 44
    box_h = len(curves) * 20 + 10
    if legend_loc == "top_right":
        lx0, ly0 = px1 - box_w - 8, py0 + 8
    elif legend_loc == "mid_right":
        lx0, ly0 = px1 - box_w - 8, py0 + int(0.17 * (py1 - py0))
    elif legend_loc == "bottom_right":
        lx0, ly0 = px1 - box_w - 8, py1 - box_h - 8
    else:  # bottom_left
        lx0, ly0 = px0 + 8, py1 - box_h - 8
    draw.rectangle([lx0, ly0, lx0 + box_w, ly0 + box_h], fill=(255, 255, 255), outline=(226, 232, 240), width=1)
    for idx, (_, _, col, _, label) in enumerate(curves):
        yy = ly0 + 5 + idx * 20
        draw.line([lx0+8, yy+8, lx0+28, yy+8], fill=col, width=3)
        draw.text((lx0+34, yy+1), label, fill=(30, 41, 59), font=f_ax)

def draw_physics_plots():
    pure_ccw = load_csv(os.path.join(WORK_DIR, "rattleback_pure_keel_ccw_spin.csv"))
    pure_cw  = load_csv(os.path.join(WORK_DIR, "rattleback_pure_keel_cw_spin.csv"))
    pure_tap = load_csv(os.path.join(WORK_DIR, "rattleback_pure_keel_tap.csv"))
    ctrl_ccw = load_csv(os.path.join(WORK_DIR, "rattleback_control_ccw_spin.csv"))

    W, H = 1400, 920
    img = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(img)
    f_h1 = load_font(25, True)
    f_sub = load_font(14, False)
    draw.text((30, 18), "6-DOF Rigid-Body Rolling Dynamics (Coulomb Friction + Contact-Patch Damping)", fill=(15, 23, 42), font=f_h1)
    draw.text((30, 52), "Pure-Keel GH (-8.5 deg deck, 0 deg bottom, Kr=0.078) vs Symmetric Control (0 deg)  |  PLA on glass (mu_s=0.25, mu_k=0.20)",
              fill=(71, 85, 105), font=f_sub)

    draw_plot_panel(draw, (30, 95, 685, 480), [
        (pure_ccw, "spin_rad_s", (220, 38, 38), 3, "Pure-Keel CCW (+12 -> reverses in 1.63s)"),
        (pure_cw,  "spin_rad_s", (22, 163, 74), 3, "Pure-Keel CW (-12 -> smooth glide)"),
        (pure_tap, "spin_rad_s", (37, 99, 235), 3, "Pure-Keel Tap from rest (0 -> -2.85 rad/s)"),
        (ctrl_ccw, "spin_rad_s", (148, 163, 184), 2, "Symmetric 0 deg Control (no reversal)"),
    ], "1. Spin Angular Velocity omega_z(t)", "rad/s", (-15.0, 25.0), legend_loc="top_right")

    draw_plot_panel(draw, (715, 95, 1370, 480), [
        (pure_ccw, "yaw_deg", (220, 38, 38), 3, "CCW launch (+742 -> -338 deg = 3.00 turns CW)"),
        (pure_cw,  "yaw_deg", (22, 163, 74), 3, "CW launch (-4035 deg = 11.21 turns smooth CW)"),
        (pure_tap, "yaw_deg", (37, 99, 235), 3, "Tap from rest (-641 deg = 1.78 turns CW)"),
    ], "2. Cumulative Yaw Rotation Angle (Degrees)", "deg", (-4400.0, 2800.0), legend_loc="top_right")

    draw_plot_panel(draw, (30, 505, 685, 890), [
        (pure_ccw, "roll_deg",  (245, 130, 32), 2, "Roll (peaks 27.3 deg at t=1.6s reversal)"),
        (pure_ccw, "pitch_deg", (29, 78, 216),  2, "Pitch (long axis mode, peaks 7.6 deg)"),
    ], "3. Unstable CCW Spin: Pitch-to-Roll Instability", "deg", (-32.0, 32.0), legend_loc="top_right")

    draw_plot_panel(draw, (715, 505, 1370, 890), [
        (pure_cw, "pitch_deg", (22, 163, 74), 2, "Pitch (damped from 0.35 deg to 0.00 deg)"),
        (pure_cw, "roll_deg",  (13, 148, 136), 2, "Roll (decays cleanly to 0.000 deg for t>=3s)"),
    ], "4. Steady CW Spin: Clean Asymptotic Damping", "deg", (-7.0, 7.0), legend_loc="top_right")

    out_path = os.path.join(ART_DIR, "rattleback_physics_simulation.png")
    img.save(out_path)
    print("Saved", out_path)

if __name__ == "__main__":
    draw_geometry_sheet()
    draw_physics_plots()

