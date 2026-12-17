---
venue: RAL
year: 2023
repo: Stan994265__mVIL-Fusion
url: https://github.com/Stan994265/mVIL-Fusion
commit: 3dcb644
paper: "mVIL-Fusion: Monocular Visual-Inertial-LiDAR Simultaneous Localization and Mapping in Challenging Environments"
languages: C++
ros: ROS 1 Melodic
upstream_docker: none
replication_files: Dockerfile, docker/entrypoint.sh, docker/run_demo.sh, docker/synth_bag.py, docker/evaluate.py, docker/mvil_headless.launch, docker/synthetic.yaml
base_image: ros:melodic-perception-bionic
gpu_required: "no"
data: synthetic (ray-cast textured room, 16-beam LiDAR, 200 Hz IMU, 20 Hz mono camera, 30 s, generated at run time); authors' bags (6 GB / 9.1 GB) only on Baidu Pan
demo: all 6 upstream nodes (feature_tracker_, lidar_compensator, vils_estimator, feature, local, global_ikdtree) headless on a synthetic sequence with ground truth; rigidly aligned ATE of the odometry outputs
run_command: docker build -t osrr/stan994265__mvil-fusion:demo . && docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void osrr/stan994265__mvil-fusion:demo
result: partial
result_detail: "synthetic 30 s room sequence (27.1 m path): VIL odometry ATE 0.016 m (291 poses), LiDAR pose ATE 0.014 m, local mapping (LPS) ATE 0.097 m, 9 global keyframes, no node crashed; [demo] RESULT: PASS in 2 identical runs; authors' bags (Baidu Pan only) not run, paper tables not compared"
fixes: expired ROS apt key replaced; GTSAM 4.0.3 built from source with system Eigen; fast_gicp unzipped from the bundled zip and built to build/libfast_gicp.a (path the CMakeLists link); CMake 3.10 has no -S/-B; headless launch without RViz; synthetic config (camera, extrinsics, init bounds) for the simulated rig
image_size: 3.5 GB
build_minutes: 10
work_minutes: 55
date: "2026-12-16"
---

## Summary

mVIL-Fusion is a ROS 1 catkin workspace (6 packages: VINS-Mono style VIO tightly coupled with
LiDAR GICP constraints, a LOAM-style local mapping "pseudo sensor" and an ikd-tree + Scan Context +
GTSAM global mapping back end). It built on Ubuntu 18.04 / Melodic with no source changes once
GTSAM and the bundled fast_gicp were built. The authors' only data (3indoor.bag 6 GB, outdoor.bag
9.1 GB) are on Baidu Pan, which needs an account/client, so the demo uses a synthetic sequence
generated in the container with exact ground truth: the whole pipeline initialises and tracks
a 27 m handheld-like trajectory with 1.6 cm ATE (body) and 1.4 cm (LiDAR pose). Result `partial`
because the paper's sequences and numbers could not be checked.

## Repository

- Packages: `camera_model`, `feature_tracker_`, `lidar_compensator`, `vils_estimator`
  (estimator + LiDAR front/back end, links `src/lidar_functions/fast_gicp/build/libfast_gicp.a` by
  path), `lidar_mapping` (catkin name `vils_mapping`: `feature`, `local`, `global_ikdtree`,
  `global_octree`), `config/` (MYNT EYE D120 + LeiShen C16 yaml files, RViz configs).
- No Dockerfile, no tests, no sample data; README build instructions target Ubuntu 16.04 + gcc-7.
- `USE_ES` is not defined, so the LiDAR-IMU extrinsic used is `gt_rli`/`gt_tli` from the yaml.

## Steps

1. Read README, CMakeLists, launch files and the estimator. Dependencies: Ceres, PCL, OpenCV,
   OpenMP, GTSAM (global mapping), fast_gicp (zip inside the repo, must be built to `build/`).
2. Dockerfile on `ros:melodic-perception-bionic` (gcc 7, C++17 OK for `lidar_mapping`). The ROS apt
   key in the old image has expired: the ROS source is removed and re-added with the current key.
   All compiles use `-j3` (`MAKE_JOBS=3`), all containers ran with `--cpus=3` and
   `-e NVIDIA_VISIBLE_DEVICES=void` (CPU only; ROS 1 so `ROS_DOMAIN_ID=28` is passed but unused,
   each container has its own roscore/network namespace).
3. Build 1 failed: `CMake Error: The source directory "/tmp/gtsam/build" does not exist` (CMake 3.10
   has no `-S`); switched to `mkdir build && cd build && cmake ..` for GTSAM and fast_gicp.
   Build 2 succeeded: GTSAM 4.0.3 (system Eigen, no TBB, no march=native) ~3 min, fast_gicp 14 s,
   `catkin_make -j3` of all 6 packages ~5 min (only warnings). Upstream sources are copied per
   package so that editing `docker/` does not rebuild the workspace.
4. Data: Baidu Pan only (no account registration allowed) -> wrote `docker/synth_bag.py`: a
   12 x 10 x 3.5 m room with 8 boxes, two-scale random checker texture, ray-cast 640x480 mono
   images at 20 Hz (pinhole fx=fy=350), a 16-ring (-15..15 deg, 0.4 deg azimuth) clockwise LiDAR at
   10 Hz where each column is sampled at its own time (so the upstream deskewing is exercised),
   exact 200 Hz IMU (small noise, g = 9.81), TUM ground truth. `docker/synthetic.yaml` is the
   authors' indoor yaml with only camera intrinsics (no distortion), camera/LiDAR extrinsics, the
   initialization bounds (PBC/PLB) and g_norm changed to the simulated rig; `estimate_extrinsic: 1`
   and `estimate_td: 1` kept as the authors use them. `docker/mvil_headless.launch` is the indoor
   launch file without RViz.
5. Run 1 (smooth Lissajous path): pipeline ran, but the visual-inertial initialisation (0.6 s
   window) reported `IMU excitation not enouth!`, estimated a near-zero scale and the estimate
   diverged (ATE 39 m); `global_ikdtree` then segfaulted (exit -11) on the diverged poses.
6. Added handheld-like shake (5-6 cm at 1.1-1.7 Hz, 0.05-0.06 rad at 0.7-1.4 Hz) to the trajectory
   for IMU excitation. Run 2: initialisation succeeded at the first second, LiDAR extrinsic init
   ("initial extrinsic calib success") at ~4 s, ATE 1.6 cm; no crash.
7. `global_ikdtree` publishes `/laser_localizer` with the same (first) stamp for every keyframe, so
   those 9 poses cannot be time-associated; the evaluator reports their count only.
8. Run 3 = plain default `docker run` as the non-root `demo` user, outputs in a `mktemp -d` dir:
   identical numbers, 209 s wall time (about 2 min bag generation, 60 s playback at rate 0.5).

## Result

```
[demo] generating synthetic bag (30 s) ...
[demo] playing bag at rate 0.5 ...
      1 [ INFO] Initialization finish!
      1 [ WARN] initial extrinsic calib success
[eval] vils_estimator body (VIL odom) poses= 291  span= 29.0 s  path= 27.1 m  ATE rmse=0.016 m  max=0.075 m  (0.06 % of path)
[eval] local mapping (LPS)          poses= 274  span= 27.3 s  path= 25.7 m  ATE rmse=0.097 m  max=0.195 m  (0.38 % of path)
[eval] global map (ikd-tree+SC)     poses=   9  (all stamps identical, no time association; ATE not computed)
[eval] vils_estimator lidar_pose    poses= 274  span= 27.3 s  path= 25.7 m  ATE rmse=0.014 m  max=0.046 m  (0.05 % of path)
[eval] nodes crashed during playback: none (all 6 ran to the end)
[demo] RESULT: PASS (body ATE 0.016 m, limit 0.30 m; 274 lidar poses, 274 local-map poses, 9 global poses)
```

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/Stan994265__mVIL-Fusion.git
cd Stan994265__mVIL-Fusion
docker build -t osrr/stan994265__mvil-fusion:demo .          # ~10 min with 3 jobs
docker run --rm osrr/stan994265__mvil-fusion:demo            # ~3.5 min, prints [demo] RESULT
# keep the outputs (bag, ground truth, Frontend.txt, logs):
mkdir -p out && chmod 777 out
docker run --rm -e DEMO_OUT=/out -v $PWD/out:/out osrr/stan994265__mvil-fusion:demo
# authors' data (download 3indoor.bag from the Baidu Pan link in README.md to <data>):
docker run --rm -it -v <data>:/bags osrr/stan994265__mvil-fusion:demo bash
#   roslaunch /catkin_ws/src/mVIL-Fusion/docker/mvil_headless.launch \
#       config_path:=/catkin_ws/src/mVIL-Fusion/config/mynteye_leishen_indoor.yaml vils_path:=/tmp/ &
#   rosbag play /bags/3indoor.bag
```

Env vars: `DEMO_DURATION` (s, default 30), `DEMO_RATE` (bag rate, default 0.5), `DEMO_BAG`/`DEMO_GT`.

## Limitations / notes

- The paper's datasets (Baidu Pan, 6 GB and 9.1 GB, no ground truth mentioned) were not obtained,
  so none of the paper's trajectories/tables were reproduced; only the full pipeline on a synthetic
  sequence with exact ground truth. The synthetic scene is easy (perfect global-shutter images,
  exact time sync, no motion blur, known LiDAR extrinsic), so the cm-level ATE says the code works,
  not how it compares with the paper.
- With a smooth trajectory (low acceleration) the short 0.6 s visual-inertial initialisation picks a
  wrong scale and the system diverges; afterwards `global_ikdtree` segfaulted. Realistic handheld
  shake fixes it.
- `/laser_localizer` keyframes all carry the first keyframe's stamp (upstream behaviour), so the
  global-map trajectory is not scored; Scan Context found no loop on this 30 s sequence.
- CPU only; no GPU path exists or is needed. `fast_gicp` uses `NumThreads: 4` from the yaml.

## Reviewer note (2026-12-16)

Partial confirmed. The full pipeline (6 nodes, no source changes) runs headless on a synthetic room sequence with cm-level odometry error, but the authors' bags are only on Baidu Pan (account required), so no paper sequence or table was checked. The synthetic trajectory needed added shake for IMU initialization, so a smooth path diverges. That is worth knowing, but it is a property of VIO initialization, not a bug. The global keyframe timestamps are all identical, so the global map was not scored.
