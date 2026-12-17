#!/bin/bash
# Headless mVIL-Fusion demo on a synthetic room sequence with ground truth.
# Env: DEMO_OUT (output dir, default: new tempdir), DEMO_DURATION (s, default 30),
#      DEMO_RATE (rosbag play rate, default 0.5), DEMO_BAG / DEMO_GT (use an existing bag + TUM ground truth).
set -u
SRC=/catkin_ws/src/mVIL-Fusion
OUT=${DEMO_OUT:-$(mktemp -d)}
mkdir -p "$OUT/vils"
DUR=${DEMO_DURATION:-30}
RATE=${DEMO_RATE:-0.5}
BAG=${DEMO_BAG:-$OUT/synthetic.bag}
GT=${DEMO_GT:-$OUT/groundtruth.txt}
export ROS_LOG_DIR="$OUT/roslog"

if [ ! -f "$BAG" ]; then
    echo "[demo] generating synthetic bag (${DUR} s) ..."
    python "$SRC/docker/synth_bag.py" "$BAG" "$GT" "$DUR" || { echo "[demo] RESULT: FAIL (bag generation)"; exit 1; }
fi

roscore -p "${ROS_PORT:-11311}" > "$OUT/roscore.log" 2>&1 &
CORE=$!
sleep 3
roslaunch "$SRC/docker/mvil_headless.launch" vils_path:="$OUT/vils/" > "$OUT/launch.log" 2>&1 &
LAUNCH=$!
rosbag record -O "$OUT/result.bag" /vils_estimator/odometry /vils_estimator/lidar_pose \
    /aft_mapped_to_init /laser_localizer __name:=demo_recorder > "$OUT/record.log" 2>&1 &
sleep 5
echo "[demo] playing bag at rate ${RATE} ..."
rosbag play -q -r "$RATE" "$BAG"
sleep 5
rosnode kill demo_recorder > /dev/null 2>&1
sleep 2
kill -INT "$LAUNCH"; wait "$LAUNCH"
kill -INT "$CORE"; wait "$CORE"
grep -rhiE "initial extrinsic calib success|Initialization finish|has died|segmentation" "$OUT/launch.log" "$OUT/roslog" 2>/dev/null | sort | uniq -c | head -20
python "$SRC/docker/evaluate.py" "$GT" "$OUT/vils/Frontend.txt" "$OUT/result.bag" "$OUT/launch.log"
STATUS=$?
echo "[demo] outputs in $OUT"
exit $STATUS
