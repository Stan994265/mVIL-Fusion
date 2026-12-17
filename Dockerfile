# mVIL-Fusion (RAL 2023) -- monocular visual-inertial-LiDAR SLAM, ROS 1 Melodic, CPU only.
#
# Build (from the repository root; MAKE_JOBS caps the parallel compile jobs):
#   docker build -t osrr/stan994265__mvil-fusion:demo .
#   docker build --build-arg MAKE_JOBS=3 -t osrr/stan994265__mvil-fusion:demo .
#
# Headless demo (default CMD): generates a small synthetic rosbag (textured room,
# 16-beam LiDAR, 200 Hz IMU, 640x480 mono camera, known ground truth), runs the full
# mVIL-Fusion pipeline (feature_tracker_, lidar_compensator, vils_estimator,
# feature/local/global_ikdtree) without RViz, records the odometry and prints the
# trajectory error against ground truth and a final "[demo] RESULT: PASS|FAIL" line:
#   docker run --rm osrr/stan994265__mvil-fusion:demo
#
# Run on the authors' bags (3indoor.bag / outdoor.bag, Baidu Pan link in README.md):
#   docker run --rm -it -v /path/to/bags:/bags osrr/stan994265__mvil-fusion:demo bash
#   roslaunch /catkin_ws/src/mVIL-Fusion/docker/mvil_headless.launch &   # or the upstream
#   rosbag play /bags/3indoor.bag                                         # launch files with rviz:=false
#
# GUI (RViz) on a Linux host with X11:
#   xhost +local:docker
#   docker run --rm -it -e DISPLAY=$DISPLAY -v /tmp/.X11-unix:/tmp/.X11-unix \
#       osrr/stan994265__mvil-fusion:demo roslaunch vils_estimator mynteye_leishen_indoor.launch

FROM ros:melodic-perception-bionic

ARG MAKE_JOBS=3
ENV DEBIAN_FRONTEND=noninteractive

# The ROS apt key baked into old images has expired: drop the old source and fetch the current key.
RUN rm -f /etc/apt/sources.list.d/ros*.list \
    && apt-get update && apt-get install -y --no-install-recommends curl ca-certificates gnupg2 \
    && curl -fsSL https://raw.githubusercontent.com/ros/rosdistro/master/ros.key | gpg --dearmor -o /usr/share/keyrings/ros-archive-keyring.gpg \
    && echo "deb [signed-by=/usr/share/keyrings/ros-archive-keyring.gpg] http://packages.ros.org/ros/ubuntu bionic main" \
        > /etc/apt/sources.list.d/ros1.list \
    && apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake git unzip wget \
        libceres-dev libgoogle-glog-dev libboost-all-dev libtbb-dev \
        ros-melodic-pcl-ros ros-melodic-cv-bridge ros-melodic-image-transport \
        ros-melodic-tf ros-melodic-tf-conversions ros-melodic-dynamic-reconfigure \
        ros-melodic-rosbag python-numpy python-yaml \
    && rm -rf /var/lib/apt/lists/*

# GTSAM 4.0.3 from source against the system Eigen (only global_ikdtree/global_octree need it).
RUN git clone --depth 1 -b 4.0.3 https://github.com/borglab/gtsam.git /tmp/gtsam \
    && mkdir /tmp/gtsam/build && cd /tmp/gtsam/build && cmake .. -DCMAKE_BUILD_TYPE=Release \
        -DGTSAM_USE_SYSTEM_EIGEN=ON -DGTSAM_BUILD_TESTS=OFF -DGTSAM_BUILD_EXAMPLES_ALWAYS=OFF \
        -DGTSAM_BUILD_WITH_MARCH_NATIVE=OFF -DGTSAM_WITH_TBB=OFF -DGTSAM_BUILD_UNSTABLE=OFF \
    && make -j"${MAKE_JOBS}" install \
    && ldconfig && cd / && rm -rf /tmp/gtsam

# Upstream sources only (docker/ is copied last so editing the demo does not trigger a rebuild).
WORKDIR /catkin_ws/src/mVIL-Fusion
COPY camera_model camera_model
COPY config config
COPY feature_tracker_ feature_tracker_
COPY lidar_compensator lidar_compensator
COPY lidar_mapping lidar_mapping
COPY vils_estimator vils_estimator

# fast_gicp is shipped as a zip; vils_estimator and lidar_mapping link build/libfast_gicp.a by path.
RUN cd /catkin_ws/src/mVIL-Fusion/vils_estimator/src/lidar_functions \
    && unzip -q -o fast_gicp-master.zip -d /tmp/fg \
    && cp -rn /tmp/fg/fast_gicp-master/. fast_gicp/ && rm -rf /tmp/fg \
    && mkdir -p fast_gicp/build && cd fast_gicp/build \
    && cmake .. -DCMAKE_BUILD_TYPE=Release -DBUILD_apps=OFF -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
    && make -j"${MAKE_JOBS}" && cd ../.. \
    && touch fast_gicp/CATKIN_IGNORE

RUN . /opt/ros/melodic/setup.sh && cd /catkin_ws \
    && catkin_make -DCMAKE_BUILD_TYPE=Release -j"${MAKE_JOBS}" \
    && mkdir -p /catkin_ws/src/mVIL-Fusion/output

RUN useradd -m -s /bin/bash demo && chown -R demo:demo /catkin_ws/src/mVIL-Fusion/output
COPY docker docker
COPY docker/entrypoint.sh /entrypoint.sh
USER demo
WORKDIR /home/demo
ENTRYPOINT ["/entrypoint.sh"]
CMD ["bash", "/catkin_ws/src/mVIL-Fusion/docker/run_demo.sh"]
