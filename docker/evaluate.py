#!/usr/bin/env python
"""Score an mVIL-Fusion run against TUM ground truth.

Usage: evaluate.py <groundtruth.txt> <Frontend.txt> <result.bag> <roslaunch.log>

- Frontend.txt (written by vils_estimator): IMU/body positions -> ATE vs. ground-truth body.
- result.bag: /vils_estimator/lidar_pose, /aft_mapped_to_init (local LiDAR mapping) and
  /laser_localizer (global map) are LiDAR-frame poses -> ATE vs. ground-truth LiDAR origin.
Each trajectory is rigidly aligned (rotation + translation, no scale) before the RMSE.
Prints a "[demo] RESULT: PASS|FAIL" line (exit code 0/1).
"""
import os
import re
import sys

import numpy as np
import rosbag

T_BL = np.array([0.0, 0.0, 0.10])  # lidar origin in body (docker/synth_bag.py)
ATE_LIMIT = 0.30  # m, body trajectory RMSE allowed for PASS
MIN_POSES = 100


def quat_to_rot(q):
    x, y, z, w = q
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                     [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


def align_rmse(est, ref):
    """Rigid (SE3) Umeyama alignment of est onto ref; returns RMSE and max error."""
    mu_e, mu_r = est.mean(0), ref.mean(0)
    u, _, vt = np.linalg.svd((ref - mu_r).T.dot(est - mu_e))
    s = np.diag([1.0, 1.0, np.sign(np.linalg.det(u.dot(vt)))])
    r = u.dot(s).dot(vt)
    err = np.linalg.norm(ref - (est - mu_e).dot(r.T) - mu_r, axis=1)
    return np.sqrt(np.mean(err ** 2)), err.max()


def associate(t_est, gt_t, max_dt=0.006):
    idx = np.clip(np.searchsorted(gt_t, t_est), 1, len(gt_t) - 1)
    idx = np.where(np.abs(gt_t[idx - 1] - t_est) < np.abs(gt_t[idx] - t_est), idx - 1, idx)
    ok = np.abs(gt_t[idx] - t_est) < max_dt
    return idx, ok


def score(name, t, pos, gt_t, gt_p):
    if len(t) < 3:
        print("[eval] %-28s poses=%4d  (not enough poses)" % (name, len(t)))
        return None
    if t[-1] - t[0] < 1e-6:  # global_ikdtree stamps every keyframe with the same (first) time
        print("[eval] %-28s poses=%4d  (all stamps identical, no time association; ATE not computed)" % (name, len(t)))
        return None
    idx, ok = associate(np.asarray(t), gt_t)
    est, ref = np.asarray(pos)[ok], gt_p[idx[ok]]
    rmse, emax = align_rmse(est, ref)
    length = np.sum(np.linalg.norm(np.diff(ref, axis=0), axis=1))
    print("[eval] %-28s poses=%4d  span=%5.1f s  path=%5.1f m  ATE rmse=%.3f m  max=%.3f m  (%.2f %% of path)"
          % (name, ok.sum(), t[-1] - t[0], length, rmse, emax, 100.0 * rmse / max(length, 1e-6)))
    return rmse, ok.sum()


def main():
    gt_file, front_file, result_bag, launch_log = sys.argv[1:5]
    gt = np.loadtxt(gt_file)
    gt_t, gt_p = gt[:, 0], gt[:, 1:4]
    gt_l = np.array([p + quat_to_rot(q).dot(T_BL) for p, q in zip(gt_p, gt[:, 4:8])])

    body = None
    if os.path.exists(front_file) and os.path.getsize(front_file) > 0:
        fr = np.loadtxt(front_file, ndmin=2)
        body = score("vils_estimator body (VIL odom)", fr[:, 0], fr[:, 1:4], gt_t, gt_p)
    else:
        print("[eval] no Frontend.txt written")

    counts = {}
    if os.path.exists(result_bag):
        topics = {"/vils_estimator/lidar_pose": "vils_estimator lidar_pose",
                  "/aft_mapped_to_init": "local mapping (LPS)",
                  "/laser_localizer": "global map (ikd-tree+SC)"}
        data = dict((k, ([], [])) for k in topics)
        for topic, msg, _ in rosbag.Bag(result_bag).read_messages(topics=list(topics)):
            p = msg.pose.pose.position
            data[topic][0].append(msg.header.stamp.to_sec())
            data[topic][1].append([p.x, p.y, p.z])
        for k, label in sorted(topics.items()):
            counts[k] = len(data[k][0])
            score(label, data[k][0], data[k][1], gt_t, gt_l)

    log = open(launch_log).read() if os.path.exists(launch_log) else ""
    dead = sorted(set(re.findall(r"\[([A-Za-z_]+)-\d+\] process has died", log)))
    print("[eval] nodes crashed during playback: %s" % (", ".join(dead) if dead else "none (all 6 ran to the end)"))

    ok = body is not None and body[1] >= MIN_POSES and body[0] < ATE_LIMIT and not dead
    print("[demo] RESULT: %s (body ATE %s m, limit %.2f m; %d lidar poses, %d local-map poses, %d global poses)"
          % ("PASS" if ok else "FAIL", "%.3f" % body[0] if body else "n/a", ATE_LIMIT,
             counts.get("/vils_estimator/lidar_pose", 0), counts.get("/aft_mapped_to_init", 0),
             counts.get("/laser_localizer", 0)))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
