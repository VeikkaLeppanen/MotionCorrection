#!/usr/bin/env python3
"""
Visualise translations and rotations from a tracking_log CSV file.

Usage:
    python check_tracking_log.py <tracking_log.csv> [--trigger <trigger_csv>]

The script:
  - Loads SUBJECT rows from the CSV.
  - Applies the same quat_z sign-continuity correction as the C++ pipeline.
  - Computes position (x, y, z) and rotation angle (degrees) relative to the
    first sample (equivalent to T0_inv * T_i).
  - Optionally overlays trigger onset markers from a trigger CSV.
  - Plots all channels as a time-series.
"""

import argparse
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec


# ---------------------------------------------------------------------------
# Math helpers (mirrors the C++ aux_math logic)
# ---------------------------------------------------------------------------

def quat_to_rotation_matrix(w, x, y, z):
    """Convert quaternion [w,x,y,z] to 3×3 rotation matrix (same formula as aux_math.h)."""
    R = np.array([
        [w*w + x*x - y*y - z*z,  2*(x*y - w*z),           2*(x*z + w*y)],
        [2*(x*y + w*z),           w*w - x*x + y*y - z*z,  2*(y*z - w*x)],
        [2*(x*z - w*y),           2*(y*z + w*x),           w*w - x*x - y*y + z*z],
    ])
    return R


def rot_dot(R1, R2):
    """Sum of element-wise products of the 3×3 rotation blocks (range −3 … +3)."""
    return float(np.sum(R1 * R2))


def rotation_angle_deg(R):
    """Angle of rotation matrix R in degrees (from trace)."""
    cos_theta = np.clip((np.trace(R) - 1.0) / 2.0, -1.0, 1.0)
    return np.degrees(np.arccos(cos_theta))


def euler_angles_deg(R):
    """
    Decompose a 3×3 rotation matrix into ZYX Euler angles in degrees.
    Returns (rx, ry, rz) — rotations around X, Y, Z axes respectively.
    """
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


def fix_quat_z_sign(rows):
    """
    Apply the same sign-continuity correction as the C++ pipeline.
    The binary → CSV parser always reconstructs quat_z ≥ 0 via sqrt(…).
    For each sample we compare the +z and -z variants against the previous
    rotation matrix and keep the one with higher rotDot.
    """
    fixed = []
    prev_R = None
    for row in rows:
        w, x, y, z = row['quat_w'], row['quat_x'], row['quat_y'], row['quat_z']
        R_pos = quat_to_rotation_matrix(w, x, y, z)
        if prev_R is not None:
            R_neg = quat_to_rotation_matrix(w, x, y, -z)
            if rot_dot(prev_R, R_neg) > rot_dot(prev_R, R_pos):
                z = -z
                R_pos = R_neg
        fixed.append({**row, 'quat_z': z, '_R': R_pos})
        prev_R = R_pos
    return fixed


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="Plot tracking log translations and rotations.")
    parser.add_argument("csv", help="Path to tracking_log CSV (SUBJECT rows used)")
    parser.add_argument("--trigger", "-t", help="Optional trigger CSV (column: sequence_number)")
    parser.add_argument("--tool", default="SUBJECT", help="Tool name to use (default: SUBJECT)")
    args = parser.parse_args()

    # ── Load tracking CSV ──────────────────────────────────────────────────
    df = pd.read_csv(args.csv)
    df = df[df['tool_name'] == args.tool].copy()
    df = df[df['status'] == 'OK'].reset_index(drop=True)

    if df.empty:
        print(f"No OK rows found for tool '{args.tool}' in {args.csv}", file=sys.stderr)
        sys.exit(1)

    print(f"Loaded {len(df)} OK samples for tool '{args.tool}'.")

    # ── Apply sign-continuity correction ──────────────────────────────────
    rows = df[['quat_w', 'quat_x', 'quat_y', 'quat_z']].to_dict('records')
    fixed = fix_quat_z_sign(rows)
    R_matrices = [r['_R'] for r in fixed]
    df['quat_z'] = [r['quat_z'] for r in fixed]

    # ── Compute relative transforms (relative to first sample) ────────────
    T0 = np.eye(4)
    T0[:3, :3] = R_matrices[0]
    T0[:3, 3]  = df.iloc[0][['pos_x', 'pos_y', 'pos_z']].values
    T0_inv = np.linalg.inv(T0)

    rel_tx, rel_ty, rel_tz, rot_angles = [], [], [], []
    euler_rx, euler_ry, euler_rz = [], [], []
    for i, row in df.iterrows():
        idx = df.index.get_loc(i)
        T = np.eye(4)
        T[:3, :3] = R_matrices[idx]
        T[:3, 3]  = row[['pos_x', 'pos_y', 'pos_z']].values

        T_rel = T0_inv @ T
        rel_tx.append(T_rel[0, 3])
        rel_ty.append(T_rel[1, 3])
        rel_tz.append(T_rel[2, 3])
        rot_angles.append(rotation_angle_deg(T_rel[:3, :3]))
        rx, ry, rz = euler_angles_deg(T_rel[:3, :3])
        euler_rx.append(rx)
        euler_ry.append(ry)
        euler_rz.append(rz)

    df['rel_tx']    = rel_tx
    df['rel_ty']    = rel_ty
    df['rel_tz']    = rel_tz
    df['rot_angle'] = rot_angles
    df['euler_rx']  = euler_rx
    df['euler_ry']  = euler_ry
    df['euler_rz']  = euler_rz

    # Time axis: prefer sequence_number, fall back to timestamp_us
    if 'sequence_number' in df.columns:
        t = df['sequence_number'].values
        t_label = "Sequence number"
    else:
        t = df['timestamp_us'].values / 1e6
        t_label = "Time (s)"

    # ── Load triggers ──────────────────────────────────────────────────────
    trigger_seqs = []
    if args.trigger:
        tdf = pd.read_csv(args.trigger)
        col = next((c for c in tdf.columns if 'seq' in c.lower()), None)
        if col:
            trigger_seqs = tdf[col].values
            print(f"Loaded {len(trigger_seqs)} trigger events.")
        else:
            print(f"Warning: no sequence column found in {args.trigger}", file=sys.stderr)

    # ── Plot ───────────────────────────────────────────────────────────────
    fig = plt.figure(figsize=(14, 12))
    fig.suptitle(f"Tracking log: {args.csv}", fontsize=11)
    gs = gridspec.GridSpec(3, 1, hspace=0.4)

    ax_t = fig.add_subplot(gs[0])
    ax_e = fig.add_subplot(gs[1], sharex=ax_t)
    ax_r = fig.add_subplot(gs[2], sharex=ax_t)

    # Translation
    ax_t.plot(t, df['rel_tx'], label='x', color='C0')
    ax_t.plot(t, df['rel_ty'], label='y', color='C1')
    ax_t.plot(t, df['rel_tz'], label='z', color='C2')
    ax_t.set_ylabel("Translation (mm)")
    ax_t.set_title("Relative translation (vs. first sample)")
    ax_t.legend(loc='upper right')
    ax_t.grid(True, alpha=0.3)

    # Euler angles
    ax_e.plot(t, df['euler_rx'], label='rx (around X)', color='C0')
    ax_e.plot(t, df['euler_ry'], label='ry (around Y)', color='C1')
    ax_e.plot(t, df['euler_rz'], label='rz (around Z)', color='C2')
    ax_e.axhline(0, color='k', linewidth=0.5)
    ax_e.set_ylabel("Euler angle (°)")
    ax_e.set_title("Euler angles — ZYX convention (vs. first sample)")
    ax_e.legend(loc='upper right')
    ax_e.grid(True, alpha=0.3)

    # Total rotation angle
    ax_r.plot(t, df['rot_angle'], color='C3', label='rotation angle')
    ax_r.set_ylabel("Rotation angle (°)")
    ax_r.set_xlabel(t_label)
    ax_r.set_title("Relative rotation angle (vs. first sample)")
    ax_r.grid(True, alpha=0.3)

    # Trigger markers
    for ax in (ax_t, ax_e, ax_r):
        for seq in trigger_seqs:
            ax.axvline(seq, color='gray', alpha=0.4, linewidth=0.7, zorder=0)

    if trigger_seqs:
        ax_t.axvline(trigger_seqs[0], color='gray', alpha=0.4, linewidth=0.7,
                     label='trigger', zorder=0)
        ax_t.legend(loc='upper right')

    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
