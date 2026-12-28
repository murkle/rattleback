#!/usr/bin/env python3
"""
Parametric Homogeneous (100% Infill, Zero-Void) Side-Printable Rattleback Generator
Uses only the Python standard library (math, struct, argparse, os).

Physics & Geometry Summary:
  Lower keel surface (rocking contact hull):
      z_bot(x, y) = 0.5 * (Qb_xx * x^2 + 2 * Qb_xy * x * y + Qb_yy * y^2)
  Upper twisted deck surface (rotates principal inertia tensor without adding voids):
      z_top(x, y) = H - 0.5 * (Qt_xx * x^2 + 2 * Qt_xy * x * y + Qt_yy * y^2)

  Planform boundary (x, y) = min(sewn intersection z_top == z_bot, |y| <= b_clip, |x| <= x_clip).
  Setting |y| <= b_clip with b_clip < ry_bot caps overhang <= ~42 deg and forms two flat longitudinal
  build-plate pads on +/-b_clip. Rotating +90 deg about X places the flat rail at Z_print = 0,
  putting the shallow keel radius (~300 mm) inside continuous XY extrusion perimeters instead of
  coarse Z-staircase steps.

Presets:
  - pure    : Pure-Keel Twisted-Deck (bot_skew = 0.0 deg, top_skew = -8.5 deg, Garcia-Hubbard Kr = 0.078)
  - stealth : Stealth Opposed-Skew   (bot_skew = +1.5 deg, top_skew = -4.0 deg, Garcia-Hubbard Kr = 0.081)
  - control : Symmetric Non-Reversing (bot_skew = 0.0 deg, top_skew = 0.0 deg)
"""

import argparse
import math
import os
import struct
from collections import Counter


PRESETS = {
    "pure": {
        "H": 0.0175,
        "rx_bot": 0.300,
        "ry_bot": 0.0135,
        "bot_skew_deg": 0.0,
        "rx_top": 0.276,
        "ry_top": 0.0200,
        "top_skew_deg": -8.5,
        "b_clip": 0.0106,
        "x_clip_frac": 0.94,
    },
    "stealth": {
        "H": 0.0175,
        "rx_bot": 0.300,
        "ry_bot": 0.0135,
        "bot_skew_deg": 1.5,
        "rx_top": 0.276,
        "ry_top": 0.0200,
        "top_skew_deg": -4.0,
        "b_clip": 0.0106,
        "x_clip_frac": 0.94,
    },
    "control": {
        "H": 0.0175,
        "rx_bot": 0.300,
        "ry_bot": 0.0135,
        "bot_skew_deg": 0.0,
        "rx_top": 0.276,
        "ry_top": 0.0200,
        "top_skew_deg": 0.0,
        "b_clip": 0.0106,
        "x_clip_frac": 0.94,
    },
}

PRESETS.update({
    "pure_v2": {
        "H": 0.0170,
        "rx_bot": 0.400,
        "ry_bot": 0.0122,
        "bot_skew_deg": 0.0,
        "rx_top": 0.368,
        "ry_top": 0.0195,
        "top_skew_deg": -14.0,
        "b_clip": 0.0095,
        "x_clip_frac": 0.94,
    },
    "stealth_v2": {
        "H": 0.0168,
        "rx_bot": 0.385,
        "ry_bot": 0.0122,
        "bot_skew_deg": 0.8,
        "rx_top": 0.355,
        "ry_top": 0.0198,
        "top_skew_deg": -8.8,
        "b_clip": 0.0095,
        "x_clip_frac": 0.94,
    },
})


def make_quad(rx, ry, skew_deg):
    th = math.radians(skew_deg)
    c, s = math.cos(th), math.sin(th)
    kx, ky = 1.0 / rx, 1.0 / ry
    return (
        c * c * kx + s * s * ky,
        c * s * (kx - ky),
        s * s * kx + c * c * ky,
    )


def eval_quad(qxx, qxy, qyy, x, y):
    return 0.5 * (qxx * x * x + 2.0 * qxy * x * y + qyy * y * y)


def build_mesh(params, n_ang=360, n_rad=64):
    qbxx, qbxy, qbyy = make_quad(params["rx_bot"], params["ry_bot"], params["bot_skew_deg"])
    qtxx, qtxy, qtyy = make_quad(params["rx_top"], params["ry_top"], params["top_skew_deg"])
    qsxx, qsxy, qsyy = qbxx + qtxx, qbxy + qtxy, qbyy + qtyy

    H = params["H"]
    b_clip = params["b_clip"]
    x_y0_max = math.sqrt(2.0 * H / qsxx)
    x_clip = params["x_clip_frac"] * x_y0_max

    th_arr = [2.0 * math.pi * ia / n_ang for ia in range(n_ang)]
    for y_c in (-b_clip, b_clip):
        A, B, C = 0.5 * qsxx, qsxy * y_c, 0.5 * qsyy * y_c * y_c - H
        disc = B * B - 4.0 * A * C
        if disc > 0.0:
            sd = math.sqrt(disc)
            for xr in ((-B - sd) / (2.0 * A), (-B + sd) / (2.0 * A)):
                if abs(xr) <= x_clip:
                    th_arr.append(math.atan2(y_c, xr) % (2.0 * math.pi))
    for x_c in (-x_clip, x_clip):
        A, B, C = 0.5 * qsyy, qsxy * x_c, 0.5 * qsxx * x_c * x_c - H
        disc = B * B - 4.0 * A * C
        if disc > 0.0:
            sd = math.sqrt(disc)
            for yr in ((-B - sd) / (2.0 * A), (-B + sd) / (2.0 * A)):
                if abs(yr) <= b_clip:
                    th_arr.append(math.atan2(yr, x_c) % (2.0 * math.pi))
    for x_c in (-x_clip, x_clip):
        for y_c in (-b_clip, b_clip):
            th_arr.append(math.atan2(y_c, x_c) % (2.0 * math.pi))

    th_arr.sort()
    th_uniq = []
    for th in th_arr:
        if not th_uniq or th - th_uniq[-1] > 1e-5:
            th_uniq.append(th)
    if len(th_uniq) > 2 and (2.0 * math.pi - th_uniq[-1] + th_uniq[0]) < 1e-5:
        th_uniq.pop()
    na = len(th_uniq)

    rmax_arr = []
    for th in th_uniq:
        cth, sth = math.cos(th), math.sin(th)
        qd = 0.5 * (qsxx * cth * cth + 2.0 * qsxy * cth * sth + qsyy * sth * sth)
        r = math.sqrt(H / qd)
        if abs(sth) > 1e-12:
            r = min(r, b_clip / abs(sth))
        if abs(cth) > 1e-12:
            r = min(r, x_clip / abs(cth))
        rmax_arr.append(r)

    verts = [(0.0, 0.0, 0.0)]  # bot_center = 0
    bot_ring_start = 1
    for ir in range(1, n_rad + 1):
        s = ir / float(n_rad)
        for ia in range(na):
            rad = s * rmax_arr[ia]
            x, y = rad * math.cos(th_uniq[ia]), rad * math.sin(th_uniq[ia])
            verts.append((x, y, eval_quad(qbxx, qbxy, qbyy, x, y)))

    def b_idx(ir, ia):
        return bot_ring_start + (ir - 1) * na + (ia % na)

    top_center = len(verts)
    verts.append((0.0, 0.0, H))
    top_ring_idx = [-1] * (n_rad * na)
    for ir in range(1, n_rad + 1):
        s = ir / float(n_rad)
        for ia in range(na):
            rad = s * rmax_arr[ia]
            x, y = rad * math.cos(th_uniq[ia]), rad * math.sin(th_uniq[ia])
            zb = eval_quad(qbxx, qbxy, qbyy, x, y)
            zt = H - eval_quad(qtxx, qtxy, qtyy, x, y)
            bi = b_idx(n_rad, ia)
            if ir == n_rad and abs(zt - zb) < 1e-6:
                top_ring_idx[(ir - 1) * na + ia] = bi
            else:
                top_ring_idx[(ir - 1) * na + ia] = len(verts)
                verts.append((x, y, zt))

    def t_idx(ir, ia):
        return top_ring_idx[(ir - 1) * na + (ia % na)]

    tris = []
    for ia in range(na):
        ia2 = (ia + 1) % na
        tris.append((0, b_idx(1, ia2), b_idx(1, ia)))
        tris.append((top_center, t_idx(1, ia), t_idx(1, ia2)))

    for ir in range(1, n_rad):
        for ia in range(na):
            ia2 = (ia + 1) % na
            ba, bb, bc, bd = b_idx(ir, ia), b_idx(ir, ia2), b_idx(ir + 1, ia2), b_idx(ir + 1, ia)
            tris.append((ba, bb, bc))
            tris.append((ba, bc, bd))
            ta, tb, tc, td = t_idx(ir, ia), t_idx(ir, ia2), t_idx(ir + 1, ia2), t_idx(ir + 1, ia)
            tris.append((ta, tc, tb))
            tris.append((ta, td, tc))

    for ia in range(na):
        ia2 = (ia + 1) % na
        b1, b2, t1, t2 = b_idx(n_rad, ia), b_idx(n_rad, ia2), t_idx(n_rad, ia), t_idx(n_rad, ia2)
        if b1 == t1 and b2 == t2:
            continue
        if b1 != t1 and b2 != t2:
            tris.append((b1, b2, t2))
            tris.append((b1, t2, t1))
        elif b1 == t1:
            tris.append((b1, b2, t2))
        else:
            tris.append((b1, b2, t1))

    return verts, tris


def audit_mesh(verts, tris, density=1240.0):
    V = len(verts)
    F = len(tris)
    dir_edges = Counter()
    undir_edges = Counter()
    vol = 0.0
    com_num = [0.0, 0.0, 0.0]

    min_y = min(v[1] for v in verts)
    max_ovh = 0.0
    bed_area_mm2 = 0.0

    for i0, i1, i2 in tris:
        for u, v in ((i0, i1), (i1, i2), (i2, i0)):
            dir_edges[(u, v)] += 1
            undir_edges[(min(u, v), max(u, v))] += 1

        ax, ay, az = verts[i0]
        bx, by, bz = verts[i1]
        cx, cy, cz = verts[i2]
        v6 = (
            ax * (by * cz - bz * cy)
            + ay * (bz * cx - bx * cz)
            + az * (bx * cy - by * cx)
        )
        vol += v6 / 6.0
        com_num[0] += (ax + bx + cx) * (v6 / 24.0)
        com_num[1] += (ay + by + cy) * (v6 / 24.0)
        com_num[2] += (az + bz + cz) * (v6 / 24.0)

        ux, uy, uz = bx - ax, by - ay, bz - az
        vx, vy, vz = cx - ax, cy - ay, cz - az
        nx = uy * vz - uz * vy
        ny = uz * vx - ux * vz
        nz = ux * vy - uy * vx
        area2 = math.sqrt(nx * nx + ny * ny + nz * nz)
        if area2 > 1e-16:
            nx /= area2
            ny /= area2
            nz /= area2
            if abs(ay - min_y) < 1e-6 and abs(by - min_y) < 1e-6 and abs(cy - min_y) < 1e-6 and ny < -0.99:
                bed_area_mm2 += 0.5 * area2 * 1e6
            elif ny < -1e-6:
                horiz = math.sqrt(nx * nx + nz * nz)
                max_ovh = max(max_ovh, math.degrees(math.atan2(-ny, horiz)))

    E = len(undir_edges)
    open_edges = sum(1 for c in undir_edges.values() if c == 1)
    nonmanifold_edges = sum(
        1 for (u, v), c in undir_edges.items()
        if c != 2 or dir_edges[(u, v)] != 1 or dir_edges[(v, u)] != 1
    )
    chi = V - E + F

    xs = [v[0] for v in verts]
    ys = [v[1] for v in verts]
    zs = [v[2] for v in verts]
    return {
        "V": V,
        "E": E,
        "F": F,
        "chi": chi,
        "watertight": (open_edges == 0 and nonmanifold_edges == 0),
        "open_edges": open_edges,
        "nonmanifold_edges": nonmanifold_edges,
        "len_mm": (max(xs) - min(xs)) * 1000.0,
        "wid_mm": (max(ys) - min(ys)) * 1000.0,
        "hgt_mm": (max(zs) - min(zs)) * 1000.0,
        "vol_cm3": vol * 1e6,
        "mass_g": vol * density * 1000.0,
        "com_mm": tuple(c / vol * 1000.0 for c in com_num),
        "max_ovh_deg": max_ovh,
        "bed_area_mm2": bed_area_mm2,
    }


def write_stl(path, verts, tris, orient="side", prefer="cw", preset_name="custom"):
    mirror_y = (prefer == "ccw")
    min_y = min(v[1] for v in verts)
    max_y = max(v[1] for v in verts)
    ymin_use = -max_y if mirror_y else min_y
    min_z = min(v[2] for v in verts)

    def xform(v):
        x, y, z = v
        if mirror_y:
            y = -y
        if orient == "side":
            return (x * 1000.0, -z * 1000.0, (y - ymin_use) * 1000.0)
        return (x * 1000.0, y * 1000.0, (z - min_z) * 1000.0)

    xverts = [xform(v) for v in verts]
    header_txt = f"100% Infill Homogeneous Rattleback ({preset_name}, {prefer.upper()} pref, {orient})".encode("ascii", "replace")
    header = (header_txt + b"\x00" * 80)[:80]

    with open(path, "wb") as f:
        f.write(header)
        f.write(struct.pack("<I", len(tris)))
        for i0, i1, i2 in tris:
            if mirror_y:
                i1, i2 = i2, i1
            ax, ay, az = xverts[i0]
            bx, by, bz = xverts[i1]
            cx, cy, cz = xverts[i2]
            ux, uy, uz = bx - ax, by - ay, bz - az
            vx, vy, vz = cx - ax, cy - ay, cz - az
            nx = uy * vz - uz * vy
            ny = uz * vx - ux * vz
            nz = ux * vy - uy * vx
            nlen = math.sqrt(nx * nx + ny * ny + nz * nz)
            if nlen > 0.0:
                nx, ny, nz = nx / nlen, ny / nlen, nz / nlen
            f.write(struct.pack("<12fH", nx, ny, nz, ax, ay, az, bx, by, bz, cx, cy, cz, 0))


def main():
    ap = argparse.ArgumentParser(description="Generate genuine 100%%-infill, zero-void rattleback STLs.")
    ap.add_argument("--design", choices=list(PRESETS.keys()), default="pure", help="Preset geometry")
    ap.add_argument("--prefer", choices=["cw", "ccw"], default="cw", help="Preferred stable spin direction")
    ap.add_argument("--orient", choices=["side", "flat"], default="side", help="Build-plate orientation")
    ap.add_argument("--n-ang", type=int, default=360, help="Circumferential resolution")
    ap.add_argument("--n-rad", type=int, default=64, help="Radial resolution")
    ap.add_argument("--scale", type=float, default=1.0, help="Uniform scale multiplier (e.g. 1.0 = ~125 mm)")
    ap.add_argument("--density", type=float, default=1240.0, help="Filament density in kg/m^3 (PLA ~ 1240)")
    ap.add_argument("--out", default=None, help="Output STL file path")
    args = ap.parse_args()

    params = dict(PRESETS[args.design])
    if args.scale != 1.0:
        for k in ("H", "rx_bot", "ry_bot", "rx_top", "ry_top", "b_clip"):
            params[k] *= args.scale

    verts, tris = build_mesh(params, n_ang=args.n_ang, n_rad=args.n_rad)
    stats = audit_mesh(verts, tris, density=args.density)
    if args.out is None:
        args.out = f"rattleback_{args.design}_{args.orient}print_{args.prefer}_pref.stl"

    write_stl(args.out, verts, tris, orient=args.orient, prefer=args.prefer, preset_name=args.design)
    print(f"Wrote {args.out}")
    print(
        f"  L x W x H = {stats['len_mm']:.2f} x {stats['wid_mm']:.2f} x {stats['hgt_mm']:.2f} mm | "
        f"Vol = {stats['vol_cm3']:.2f} cm^3 | Mass = {stats['mass_g']:.2f} g | "
        f"Euler chi = {stats['chi']} | watertight = {stats['watertight']} | "
        f"max_overhang = {stats['max_ovh_deg']:.2f} deg | bed_pad = {stats['bed_area_mm2']:.1f} mm^2"
    )
    if not stats["watertight"] or stats["chi"] != 2:
        raise RuntimeError("Mesh failed watertightness / genus-0 audit!")


if __name__ == "__main__":
    main()
