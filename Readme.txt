This program pertains to Trajectory Planning using Bezier curves on polynomial curves, for the starting walk movement.

It can be compiled with "g++ -Wall -g bezier_walk_opt_test.cpp -o bezier_walk_opt_test "


The file contains a main function so it can run independently for debugging purposes.

For the purpose of integration, the main function simply calls another function (with designated arguments).

The arguments (input) are as follow:

for the walking movement:
1) move_degree: the distance of the step in degrees of the circle circumference covered
2) curve_angle: the height of the step in arbitrary value (between 0-1 to curve upwards, otherwise curves downwards)
3) J_limit_ang: the maximum permitted jerk value in r/s^3

for the ascending movement:
1) height: Height of the point of contact in relation to the ground
2) distance: Distance to the point of contact in relation to the exoskeleton end effector at the sole
3) J_limit_ang: the maximum permitted jerk value in r/s^3

The programs output is as follows:
output.txt + terminal containing Time/Jerk Metrics/Error Calculation 
trajectory_result.csv containing Joint Angles and time steps
