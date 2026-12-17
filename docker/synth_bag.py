#!/usr/bin/env python
"""Write a small synthetic rosbag for mVIL-Fusion with known ground truth.

The scene is a textured room (12 x 10 x 3.5 m) with a few box obstacles. A rig made
of an IMU (body frame B: x forward, y left, z up), a forward-looking pinhole camera
and a 16-beam spinning LiDAR moves along a Lissajous trajectory with handheld-like shake (IMU excitation). The bag holds:

  /mynteye/imu/data_raw     sensor_msgs/Imu          200 Hz (exact kinematics + small noise)
  /mynteye/left/image_mono  sensor_msgs/Image mono8  20 Hz, 640x480, ray-cast
  /lslidar_point_cloud      sensor_msgs/PointCloud2  10 Hz, 16 rings (-15..15 deg), x y z intensity,
                                                     each column sampled at its own time in the sweep

and the ground-truth body trajectory is written as TUM text (t x y z qx qy qz qw).
Extrinsics match docker/synthetic.yaml.

Usage: synth_bag.py <out.bag> <groundtruth.txt> [duration_s]
"""
import sys

import numpy as np
import rosbag
import rospy
from sensor_msgs.msg import Image, Imu, PointCloud2, PointField

T0 = 1600000000.0
G = 9.81
RNG = np.random.RandomState(7)

# ---- rig ------------------------------------------------------------------
W, H, FX, FY, CX, CY = 640, 480, 350.0, 350.0, 320.0, 240.0
R_BC = np.array([[0.0, 0.0, 1.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]])  # camera -> body
T_BC = np.array([0.05, 0.0, 0.05])                                       # camera origin in body
R_BL = np.eye(3)                                                         # lidar -> body
T_BL = np.array([0.0, 0.0, 0.10])                                        # lidar origin in body

# ---- scene ----------------------------------------------------------------
ROOM_MIN = np.array([-6.0, -5.0, 0.0])
ROOM_MAX = np.array([6.0, 5.0, 3.5])
BOXES = [  # (min, max)
    (np.array([3.6, 3.0, 0.0]), np.array([4.4, 3.8, 3.5])),
    (np.array([-4.4, -3.8, 0.0]), np.array([-3.6, -3.0, 3.5])),
    (np.array([-4.5, 2.8, 0.0]), np.array([-3.0, 4.2, 1.2])),
    (np.array([3.0, -4.2, 0.0]), np.array([4.5, -2.8, 1.6])),
    (np.array([-0.4, 3.6, 0.0]), np.array([0.4, 4.4, 2.2])),
    (np.array([-0.4, -4.4, 0.0]), np.array([0.4, -3.6, 2.6])),
    (np.array([5.2, -0.6, 0.0]), np.array([6.0, 0.6, 2.0])),
    (np.array([-6.0, -0.8, 0.0]), np.array([-5.0, 0.8, 1.0])),
]


def rot(roll, pitch, yaw):
    cr, sr, cp, sp, cy, sy = np.cos(roll), np.sin(roll), np.cos(pitch), np.sin(pitch), np.cos(yaw), np.sin(yaw)
    rz = np.array([[cy, -sy, 0], [sy, cy, 0], [0, 0, 1]])
    ry = np.array([[cp, 0, sp], [0, 1, 0], [-sp, 0, cp]])
    rx = np.array([[1, 0, 0], [0, cr, -sr], [0, sr, cr]])
    return rz.dot(ry).dot(rx)


# handheld-like shake on top of the slow path: (amplitude m / rad, frequency Hz, phase)
SHAKE_P = [(0.06, 1.3, 0.0), (0.05, 1.1, 1.0), (0.05, 1.7, 2.0)]
SHAKE_R = [(0.05, 0.9, 0.3), (0.05, 1.4, 0.7), (0.06, 0.7, 1.1)]


def pose(t):
    """Body pose in world: position, rotation, plus world acceleration (analytic)."""
    p = np.array([2.5 * np.sin(0.30 * t), 2.0 * np.sin(0.45 * t + 0.5) - 2.0 * np.sin(0.5),
                  1.3 + 0.25 * np.sin(0.8 * t)])
    a = np.array([-2.5 * 0.09 * np.sin(0.30 * t), -2.0 * 0.2025 * np.sin(0.45 * t + 0.5),
                  -0.25 * 0.64 * np.sin(0.8 * t)])
    for k, (amp, f, ph) in enumerate(SHAKE_P):
        w = 2 * np.pi * f
        p[k] += amp * np.sin(w * t + ph)
        a[k] -= amp * w * w * np.sin(w * t + ph)
    e = [amp * np.sin(2 * np.pi * f * t + ph) for amp, f, ph in SHAKE_R]
    r = rot(0.12 * np.sin(0.9 * t) + e[0], 0.10 * np.sin(0.7 * t + 1.0) + e[1], 0.9 * np.sin(0.25 * t) + e[2])
    return p, r, a


def ang_vel(t, h=1e-4):
    m = pose(t - h)[1].T.dot(pose(t + h)[1])
    s = 0.5 * (m - m.T)
    return np.array([s[2, 1], s[0, 2], s[1, 0]]) / (2 * h)


def quat(r):
    w = np.sqrt(max(1e-12, 1.0 + r[0, 0] + r[1, 1] + r[2, 2])) / 2.0
    return np.array([(r[2, 1] - r[1, 2]) / (4 * w), (r[0, 2] - r[2, 0]) / (4 * w), (r[1, 0] - r[0, 1]) / (4 * w), w])


def cast(o, d):
    """Ray-cast rays o (3,) or (N,3) with directions d (N,3): return t (N,) and texture value (N,)."""
    o = np.broadcast_to(o, d.shape)
    with np.errstate(divide="ignore", invalid="ignore"):
        inv = 1.0 / d
        t1, t2 = (ROOM_MIN - o) * inv, (ROOM_MAX - o) * inv
        tfar = np.maximum(t1, t2)
        best = np.min(tfar, axis=1)
        face = np.argmin(tfar, axis=1)
        side = (d[np.arange(len(d)), face] > 0).astype(int)
        obj = np.zeros(len(d), int)
        for k, (bmin, bmax) in enumerate(BOXES):
            t1, t2 = (bmin - o) * inv, (bmax - o) * inv
            tn = np.minimum(t1, t2)
            tnear, tfar_b = np.max(tn, axis=1), np.min(np.maximum(t1, t2), axis=1)
            hit = (tnear <= tfar_b) & (tnear > 1e-3) & (tnear < best)
            best = np.where(hit, tnear, best)
            face = np.where(hit, np.argmax(tn, axis=1), face)
            side = np.where(hit, (d[np.arange(len(d)), np.argmax(tn, axis=1)] < 0).astype(int), side)
            obj = np.where(hit, k + 1, obj)
    pts = o + best[:, None] * d
    # texture: two-scale random checker in the two in-plane coordinates of the hit face
    uv = np.stack([pts[np.arange(len(d)), (face + 1) % 3], pts[np.arange(len(d)), (face + 2) % 3]], axis=1)
    seed = face * 7.0 + side * 3.0 + obj * 13.0

    def cell(scale, amp):
        ij = np.floor(uv / scale)
        x = np.sin(ij[:, 0] * 12.9898 + ij[:, 1] * 78.233 + seed * 37.719 + scale) * 43758.5453
        return amp * (x - np.floor(x))

    tex = 40.0 + cell(0.45, 140.0) + cell(0.15, 70.0)
    return best, tex


def render(p, r):
    u, v = np.meshgrid(np.arange(W) + 0.5, np.arange(H) + 0.5)
    dc = np.stack([(u - CX) / FX, (v - CY) / FY, np.ones_like(u)], axis=-1).reshape(-1, 3)
    rwc = r.dot(R_BC)
    _, tex = cast(p + r.dot(T_BC), dc.dot(rwc.T))
    img = tex.reshape(H, W)
    img = (img + np.roll(img, 1, 0) + np.roll(img, 1, 1) + np.roll(np.roll(img, 1, 0), 1, 1)) / 4.0  # light AA
    img += RNG.normal(0, 1.5, img.shape)
    return np.clip(img, 0, 255).astype(np.uint8)


ELEV = np.deg2rad(np.linspace(-15.0, 15.0, 16))
NCOL = 900  # 0.4 deg azimuth step


def lidar_scan(t0):
    """One 0.1 s sweep, clockwise like Velodyne/LeiShen; points expressed in the lidar frame
    at their own capture time (as a real driver does), column-major order."""
    times = t0 + 0.1 * np.arange(NCOL) / NCOL
    az = -2.0 * np.pi * np.arange(NCOL) / NCOL
    dl = np.stack([np.cos(ELEV)[None, :] * np.cos(az)[:, None], np.cos(ELEV)[None, :] * np.sin(az)[:, None],
                   np.sin(ELEV)[None, :] * np.ones((NCOL, 1))], axis=-1).reshape(-1, 3)
    origins, dws = [], []
    for k, tk in enumerate(times):
        p, r, _ = pose(tk - T0)
        rwl = r.dot(R_BL)
        origins.append(np.repeat((p + r.dot(T_BL))[None, :], 16, axis=0))
        dws.append(dl[16 * k:16 * (k + 1)].dot(rwl.T))
    rng, _ = cast(np.concatenate(origins), np.concatenate(dws))
    rng = rng + RNG.normal(0, 0.01, rng.shape)
    pts = dl * rng[:, None]
    ring = np.tile(np.arange(16), NCOL).astype(np.float32)
    return np.concatenate([pts.astype(np.float32), ring[:, None]], axis=1)


def cloud_msg(stamp, arr):
    msg = PointCloud2()
    msg.header.stamp = stamp
    msg.header.frame_id = "laser_link"
    msg.height, msg.width = 1, arr.shape[0]
    msg.fields = [PointField(n, 4 * i, PointField.FLOAT32, 1) for i, n in enumerate("x y z intensity".split())]
    msg.is_bigendian, msg.point_step, msg.is_dense = False, 16, True
    msg.row_step = 16 * arr.shape[0]
    msg.data = arr.astype("<f4").tobytes()
    return msg


def main():
    out_bag, out_gt = sys.argv[1], sys.argv[2]
    dur = float(sys.argv[3]) if len(sys.argv) > 3 else 30.0
    with rosbag.Bag(out_bag, "w") as bag, open(out_gt, "w") as gt:
        n_imu = int(dur * 200)
        for i in range(n_imu + 1):
            t = i / 200.0
            p, r, a = pose(t)
            stamp = rospy.Time.from_sec(T0 + t)
            m = Imu()
            m.header.stamp, m.header.frame_id = stamp, "imu"
            w = ang_vel(t) + RNG.normal(0, 0.002, 3)
            acc = r.T.dot(a + np.array([0, 0, G])) + RNG.normal(0, 0.02, 3)
            m.angular_velocity.x, m.angular_velocity.y, m.angular_velocity.z = w
            m.linear_acceleration.x, m.linear_acceleration.y, m.linear_acceleration.z = acc
            m.orientation.w = 1.0
            bag.write("/mynteye/imu/data_raw", m, stamp)
            q = quat(r)
            gt.write("%.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f\n" % ((T0 + t,) + tuple(p) + tuple(q)))
            if i % 10 == 0:  # 20 Hz camera
                img = Image()
                img.header.stamp, img.header.frame_id = stamp, "cam"
                img.height, img.width, img.encoding, img.step = H, W, "mono8", W
                img.data = render(p, r).tobytes()
                bag.write("/mynteye/left/image_mono", img, stamp)
            if i % 20 == 0 and i < n_imu:  # 10 Hz lidar, stamped at sweep start
                bag.write("/lslidar_point_cloud", cloud_msg(stamp, lidar_scan(T0 + t)), stamp)
            if i % 1000 == 0:
                sys.stdout.write("[synth] %.0f / %.0f s\n" % (t, dur))
                sys.stdout.flush()
    sys.stdout.write("[synth] wrote %s and %s\n" % (out_bag, out_gt))


if __name__ == "__main__":
    main()
