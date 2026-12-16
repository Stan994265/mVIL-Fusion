#!/bin/bash
set -e
. /opt/ros/melodic/setup.bash
. /catkin_ws/devel/setup.bash
exec "$@"
