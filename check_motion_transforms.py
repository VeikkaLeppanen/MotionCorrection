#!/usr/bin/env python3
"""
Visualise per-volume motion transforms from a *_transforms.csv file.

Usage:
    python check_motion_transforms.py <transforms.csv>

The script plots:
  - Translation parameters (tx, ty, tz in mm) per volume
  - Total rotation angle (degrees) per volume
  - Framewise displacement (FD) — sum of |Δtranslation| + |Δrotation×50mm|
"""

import argparse
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec


def rotation_angle_deg(R):
    """Angle of a 3×3 rotation matrix in degrees."""
    cos_theta = np.clip((np.trace(R) - 1.0) / 2.0, -1.0, 1.0)
    return np.degrees(np.arccos(cos_theta))


def framewise_displacement(df_sorted, radius_mm=50.0):
    """
    Compute framewise displacement after Power et al. 2012.
    FD = |Δtx| + |Δty| + |Δtz| + radius * (|Δrot_x| + |Δrot_y| + |Δrot_z|)
    Rotation angles are extracted from the 3×3 block via decomposition.
    Here we use the simpler scalar rotation-angle difference * radius.
    """
    fds = [0.0]
    for i in range(1, len(df_sorted)):
        dt = np.array([
            df_sorted['m03'].iloc[i] - df_sorted['m03'].iloc[i-1],
            df_sorted['m13'].iloc[i] - df_sorted['m13'].iloc[i-1],
            df_sorted['m23'].iloc[i] - df_sorted['m23'].iloc[i-1],
        ])

        def get_R(row):
            return np.array([
                [row['m00'], row['m01'], row['m02']],
                [row['m10'], row['m11'], row['m12']],
                [row['m20'], row['m21'], row['m22']],
            ])

        R_prev = get_R(df_sorted.iloc[i-1])
        R_curr = get_R(df_sorted.iloc[i])
        R_diff = R_prev.T @ R_curr          # relative rotation between volumes
        d_rot_deg = rotation_angle_deg(R_diff)

        fd = np.sum(np.abs(dt)) + radius_mm * np.radians(d_rot_deg)
        fds.append(fd)
    return np.array(fds)


def euler_angles_deg(R):
    """
    Decompose a 3×3 rotation matrix into ZYX Euler angles (roll, pitch, yaw)
    in degrees, matching the scipy convention Rz·Ry·Rx.
    Returns (rx, ry, rz) in degrees.
    """
    # Clamp to avoid numerical issues at ±90°
    sy = np.sqrt(R[0, 0]**2 + R[1, 0]**2)
    singular = sy < 1e-6
    if not singular:
        rx = np.degrees(np.arctan2( R[2, 1],  R[2, 2]))
        ry = np.degrees(np.arctan2(-R[2, 0],  sy))
        rz = np.degrees(np.arctan2( R[1, 0],  R[0, 0]))
    else:
        rx = np.degrees(np.arctan2(-R[1, 2],  R[1, 1]))
        ry = np.degrees(np.arctan2(-R[2, 0],  sy))
        rz = 0.0
    return rx, ry, rz


def main():
    parser = argparse.ArgumentParser(description="Plot motion transforms time-series.")
    parser.add_argument("csv", help="Path to *_transforms.csv produced by the pipeline")
    parser.add_argument("--fd-threshold", type=float, default=0.5,
                        help="FD threshold to mark bad volumes (default: 0.5 mm)")
    parser.add_argument("--radius", type=float, default=50.0,
                        help="Brain radius for FD calculation in mm (default: 50)")
    args = parser.parse_args()

    # ── Load ───────────────────────────────────────────────────────────────
    df = pd.read_csv(args.csv)
    df = df.sort_values('volume').reset_index(drop=True)

    required = ['volume', 'm00', 'm01', 'm02', 'm03',
                'm10', 'm11', 'm12', 'm13',
                'm20', 'm21', 'm22', 'm23']
    missing = [c for c in required if c not in df.columns]
    if missing:
        print(f"Error: missing columns: {missing}", file=sys.stderr)
        sys.exit(1)

    print(f"Loaded {len(df)} volume transforms.")

    # ── Derived quantities ─────────────────────────────────────────────────
    rot_angles = []
    euler_rx, euler_ry, euler_rz = [], [], []
    for _, row in df.iterrows():
        R = np.array([
            [row['m00'], row['m01'], row['m02']],
            [row['m10'], row['m11'], row['m12']],
            [row['m20'], row['m21'], row['m22']],
        ])
        rot_angles.append(rotation_angle_deg(R))
        rx, ry, rz = euler_angles_deg(R)
        euler_rx.append(rx)
        euler_ry.append(ry)
        euler_rz.append(rz)

    df['rot_angle'] = rot_angles
    df['euler_rx']  = euler_rx
    df['euler_ry']  = euler_ry
    df['euler_rz']  = euler_rz

    df['fd'] = framewise_displacement(df, radius_mm=args.radius)

    vols = df['volume'].values
    tx   = df['m03'].values
    ty   = df['m13'].values
    tz   = df['m23'].values
    rot  = df['rot_angle'].values
    fd   = df['fd'].values

    bad_mask = fd > args.fd_threshold
    n_bad = bad_mask.sum()

    print(f"Translation range — x: [{tx.min():.2f}, {tx.max():.2f}]  "
          f"y: [{ty.min():.2f}, {ty.max():.2f}]  "
          f"z: [{tz.min():.2f}, {tz.max():.2f}] mm")
    print(f"Rotation range: [{rot.min():.2f}, {rot.max():.2f}] °")
    print(f"Euler rx: [{df['euler_rx'].min():.2f}, {df['euler_rx'].max():.2f}] °  "
          f"ry: [{df['euler_ry'].min():.2f}, {df['euler_ry'].max():.2f}] °  "
          f"rz: [{df['euler_rz'].min():.2f}, {df['euler_rz'].max():.2f}] °")
    print(f"FD > {args.fd_threshold} mm: {n_bad}/{len(df)} volumes")

    # ── Plot ───────────────────────────────────────────────────────────────
    fig = plt.figure(figsize=(14, 14))
    fig.suptitle(f"Motion transforms: {args.csv}", fontsize=11)
    gs = gridspec.GridSpec(4, 1, hspace=0.45)

    ax_t = fig.add_subplot(gs[0])
    ax_e = fig.add_subplot(gs[1], sharex=ax_t)
    ax_r = fig.add_subplot(gs[2], sharex=ax_t)
    ax_f = fig.add_subplot(gs[3], sharex=ax_t)

    # Translation
    ax_t.plot(vols, tx, label='tx', color='C0')
    ax_t.plot(vols, ty, label='ty', color='C1')
    ax_t.plot(vols, tz, label='tz', color='C2')
    ax_t.axhline(0, color='k', linewidth=0.5)
    ax_t.set_ylabel("Translation (mm)")
    ax_t.set_title("Translation per volume (relative to volume 1)")
    ax_t.legend(loc='upper right')
    ax_t.grid(True, alpha=0.3)

    # Euler angles
    ax_e.plot(vols, df['euler_rx'].values, label='rx (around X)', color='C0')
    ax_e.plot(vols, df['euler_ry'].values, label='ry (around Y)', color='C1')
    ax_e.plot(vols, df['euler_rz'].values, label='rz (around Z)', color='C2')
    ax_e.axhline(0, color='k', linewidth=0.5)
    ax_e.set_ylabel("Euler angle (°)")
    ax_e.set_title("Euler angles per volume — ZYX convention (relative to volume 1)")
    ax_e.legend(loc='upper right')
    ax_e.grid(True, alpha=0.3)

    # Total rotation angle
    ax_r.plot(vols, rot, color='C3')
    ax_r.axhline(0, color='k', linewidth=0.5)
    ax_r.set_ylabel("Rotation angle (°)")
    ax_r.set_title("Total rotation angle per volume (relative to volume 1)")
    ax_r.grid(True, alpha=0.3)

    # Framewise displacement
    ax_f.plot(vols, fd, color='C4', label='FD')
    ax_f.axhline(args.fd_threshold, color='red', linewidth=1.0,
                 linestyle='--', label=f'threshold ({args.fd_threshold} mm)')
    if bad_mask.any():
        ax_f.scatter(vols[bad_mask], fd[bad_mask], color='red', zorder=5,
                     s=20, label=f'{n_bad} bad volumes')
    ax_f.set_ylabel("FD (mm)")
    ax_f.set_xlabel("Volume")
    ax_f.set_title(f"Framewise displacement  (radius={args.radius} mm)")
    ax_f.legend(loc='upper right')
    ax_f.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
