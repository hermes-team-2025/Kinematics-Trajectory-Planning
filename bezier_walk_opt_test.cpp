// Trajectory Planning using Bezier curves on polynomial curves, on the walking movement
//
// Outputs written when run:
//  output.txt + terminal     | Time/Jerk Metrics 
//  trajectory_result.csv     | Joint Angles
//  trajectory_profiles.svg   | Joint position/velocity/accel/jerk plots   (Currently disabled via comments)
//  robot_animation.html      | Joint Movement Animations                  (Currently disabled via comments)

#define _USE_MATH_DEFINES
// #include <array>
// #include <cstdio>
// #include <sstream>
// #include <string>
// #include <vector>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <chrono>
#include <unistd.h>
using namespace std;
using namespace std::chrono;

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// Small 2D vector helper (stand-in for MATLAB's [x;y] column vectors)
struct Vec2 {
    double x = 0.0, y = 0.0;
    Vec2 operator*(double s) const { return {x * s, y * s}; }
    Vec2 operator+(const Vec2& o) const { return {x + o.x, y + o.y}; }
};
inline Vec2 operator*(double s, const Vec2& v) { return v * s; }


// Analytical inverse kinematics (2-link planar arm)
bool analyticalIK(double xTarget, double yTarget, double L1, double L2, double& theta1, double& theta2) {
    const double target = std::sqrt(xTarget * xTarget + yTarget * yTarget);

    if (target > L1 + L2 || target < std::fabs(L1 - L2)) {
        std::cerr << "Warning: target unreachable!\n";
        theta1 = std::nan("");
        theta2 = std::nan("");
        return false;
    }

    theta2 = -(M_PI - std::acos((L2 * L2 + L1 * L1 - target * target) / (2.0 * L2 * L1)));
    theta1 = std::atan2(yTarget, xTarget) + std::acos((L1 * L1 + target * target - L2 * L2) / (2.0 * L1 * target));

    return true;
}

// Simple conversion function for degrees to rad
double deg2rad(double deg) {
    return deg * M_PI / 180.0;
}

// Degrees -> mm conversion for the ankle actuator
double convertDeg2mm(double theta) {
    const double a = 185.169815;    // ankle to motor-base
    const double b = 53.935162;     // ankle to motor-head
    const double cdef = 174.801208; // motor-head to motor-base (default)

    double f0 = std::acos((a * a + b * b - cdef * cdef) / (2.0 * a * b));
    double f = f0 + theta;
    double c_new = std::sqrt(a * a + b * b - 2.0 * a * b * std::cos(f));

    return c_new - cdef;
}

// Numerical gradient matching MATLAB's `gradient(y, h)`:
std::vector<double> gradientMatlab(const std::vector<double>& y, double h) {
    const int n = static_cast<int>(y.size());
    std::vector<double> g(n, 0.0);
    if (n < 2) return g;

    g[0] = (y[1] - y[0]) / h;
    g[n - 1] = (y[n - 1] - y[n - 2]) / h;
    for (int i = 1; i < n - 1; ++i) {
        g[i] = (y[i + 1] - y[i - 1]) / (2.0 * h);
    }

    return g;
}

int walk(const double move_degree, const double curve_angle, const double J_limit_ang) {

    // SYSTEM PARAMETERS
    const double L1 = 500.0; // Exo part lengths
    const double L2 = 369.0;
    // const double L3 = 112.0;
    const int Nmax = 1000; // Number of time steps (critical to reduce discretization error)

    // JOINT LIMITS
    const double q1ub = deg2rad(135);
    const double q1lb = deg2rad(-90);
    const double q2ub = deg2rad(1);
    const double q2lb = deg2rad(-150);
    const double q3ub = deg2rad(20);
    const double q3lb = deg2rad(-50);

    std::vector<std::array<double, 3>> Theta;
    std::array<std::vector<double>, 3> q, Vel_Joints, Acc_Joints, Jerk_Joints;
    std::vector<double> t, X_target, Y_target;
    double dt = 0.0, T_total = 0.0;
    std::vector<std::array<double, 9>> result;

    long long totalMicros = 0;
    auto start = high_resolution_clock::now();

    const double lean = 0.0;


    const double radius = L1+L2-0.5;
    double height = radius - radius * cos(move_degree * M_PI / 180.0); // With reference to the ground
    double distance = radius * sin(move_degree * M_PI / 180.0); // With reference to the end-effector

    const double theta_offset = (180.0 - lean) / 2.0;
    const double distance_offset = 2.0 * (L1 + L2) * std::sin((lean / 2.0) * M_PI / 180.0);
    const double y_offset = 869.0 - std::cos(theta_offset * M_PI / 180.0) * distance_offset;
    const double x_offset = std::sin(theta_offset * M_PI / 180.0) * distance_offset;

    distance = distance - x_offset;
    height = height + (869.0 - y_offset);

    //BEZIER points (3 point version)
    const Vec2 P0 = {0, 0};
    const Vec2 P1 = {distance/2, height/curve_angle};
    const Vec2 P2 = {distance, height};

    //BEZIER points (5 point version)
    // const Vec2 P0{0.0, 0.0};
    // const Vec2 P1{0.0, height / 16.0};
    // const Vec2 P2{distance / 2.0, height / 2.0};
    // const Vec2 P3{distance, height * 2.0};
    // const Vec2 P4{distance, height};

    const double displace = L1 + L2 - 0.5;
    const double x_start = 0.0, x_end = 1.0;

    // Generate Normalized Trajectory (tau = 0 to 1)
    std::vector<double> tau(Nmax + 1), s(Nmax + 1);
    
    for (int i = 0; i <= Nmax; ++i) {
        tau[i] = static_cast<double>(i) / Nmax;
        const double t3 = tau[i] * tau[i] * tau[i];
        const double t4 = t3 * tau[i];
        const double t5 = t4 * tau[i];
        s[i] = 10.0 * t3 - 15.0 * t4 + 6.0 * t5;
    }

    std::vector<double> X_temp(Nmax + 1);
    for (int i = 0; i <= Nmax; ++i) X_temp[i] = x_start + (x_end - x_start) * s[i];

    // Quartic Bezier blend through P0..P2, then rotate 90 deg and shift by `displace`
    X_target = std::vector<double>(Nmax + 1);
    Y_target = std::vector<double>(Nmax + 1);

    const double cos90 = std::cos(M_PI / 2.0), sin90 = std::sin(M_PI / 2.0);
    double u, omu, lx, ly;
    for (int i = 0; i <= Nmax; ++i) {
        u = X_temp[i];
        omu = 1.0 - u;

        //BEZIER 5 point version
        // const Vec2 l3 = P0 * std::pow(omu, 4) + P1 * (4.0 * std::pow(omu, 3) * u) + P2 * (6.0 * std::pow(omu, 2) * u * u) + P3 * (4.0 * omu * std::pow(u, 3)) + P4 * std::pow(u, 4);

        //BEZIER 3 point version
        const Vec2 l3 = P0*std::pow(omu, 2)  +  P1*(2*(omu) * u)  +  P2*std::pow(u, 2);

        lx = l3.x;
        ly = l3.y - displace;
        X_target[i] = cos90 * lx - sin90 * ly;
        Y_target[i] = sin90 * lx + cos90 * ly;
    }

    // Inverse Kinematic Calculations
    // Rows: 0 = q1, 1 = q2, 2 = q3
    Theta = std::vector<std::array<double, 3>>(Nmax + 1);
    std::printf("Calculating Inverse Kinematics for %d steps...\n", Nmax + 1);
    double q1, q2, q3;
    for (int i = 0; i <= Nmax; ++i) {
        analyticalIK(X_target[i], Y_target[i], L1, L2, q1, q2);

        q3 = -(q1 + q2);
        if (q1 > q1ub || q1 < q1lb || q2 > q2ub || q2 < q2lb || q3 > q3ub || q3 < q3lb)  {
            std::printf("## ERROR ##\n JOINT LIMIT EXCEEDED");
            return(1);
        }


        Theta[i][0] = q1;
        Theta[i][1] = q2;
        Theta[i][2] = q3;
    }

    // Time Scale calculations to ensure Jerk limit adherence
    const double dtau = 1.0 / Nmax;

    std::array<std::vector<double>, 3> vel_norm, acc_norm, jerk_norm;
    for (int j = 0; j < 3; ++j) {
        q[j].resize(Nmax + 1);

        for (int i = 0; i <= Nmax; ++i) q[j][i] = Theta[i][j];

        vel_norm[j] = gradientMatlab(q[j], dtau);
        acc_norm[j] = gradientMatlab(vel_norm[j], dtau);
        jerk_norm[j] = gradientMatlab(acc_norm[j], dtau);
    }

    double max_jerk_norm = 0.0;
    for (int j = 0; j < 3; ++j) {
        for (int i = 2; i <= Nmax - 2; ++i) {
            max_jerk_norm = std::max(max_jerk_norm, std::fabs(jerk_norm[j][i]));
        }
    }

    const double T_min = std::cbrt(max_jerk_norm / J_limit_ang);
    T_total = std::ceil(T_min * 10.0) / 10.0;

    dt = T_total / Nmax;
    t = std::vector<double>(Nmax + 1);
    for (int i = 0; i <= Nmax; ++i) t[i] = tau[i] * T_total;

    std::vector<double> mmAnkle(Nmax + 1);
    for (int i = 0; i <= Nmax; ++i) mmAnkle[i] = convertDeg2mm(Theta[i][2]);

    std::vector<double> q_sec(Nmax+1);
    const double step = move_degree / (Nmax+1 - 1);
    for (int i = 0; i < Nmax+1; ++i)  {
        q_sec[i] = i * step;
    }
    q_sec[Nmax] = move_degree; 

    // result columns: -mmAnkle, q2, -q1, 0, 0, -q_secondary, 0, q_secondary, t
    result = std::vector<std::array<double, 9>>(Nmax + 1);
    for (int i = 0; i <= Nmax; ++i) {
        result[i] = {-mmAnkle[i], Theta[i][1], -Theta[i][0], 0.0, 0.0, -q_sec[i], 0.0, q_sec[i], t[i]};
    }

    // Scale derivatives to real time
    for (int j = 0; j < 3; ++j) {
        Vel_Joints[j].resize(Nmax + 1);
        Acc_Joints[j].resize(Nmax + 1);
        Jerk_Joints[j].resize(Nmax + 1);
        for (int i = 0; i <= Nmax; ++i) {
            Vel_Joints[j][i] = vel_norm[j][i] / T_total;
            Acc_Joints[j][i] = acc_norm[j][i] / (T_total * T_total);
            Jerk_Joints[j][i] = jerk_norm[j][i] / (T_total * T_total * T_total);
        }
    }
    auto stop = high_resolution_clock::now();

    totalMicros += duration_cast<microseconds>(stop - start).count();

    const double avgSeconds = (totalMicros) * 0.000001;

    // Discretization ERROR check via fixed-step integration
    using State9 = std::array<double, 9>; // [q0,q1,q2, v0,v1,v2,a0,a1,a2]

    auto jerkAt = [&](double tq) -> std::array<double, 3> {
        tq = std::clamp(tq, t.front(), t.back());
        int idx = static_cast<int>(tq / dt);
        idx = std::clamp(idx, 0, Nmax - 1);
        const double frac = (tq - t[idx]) / dt;
        std::array<double, 3> u{};
        for (int j = 0; j < 3; ++j) {
            u[j] = Jerk_Joints[j][idx] +
                   frac * (Jerk_Joints[j][idx + 1] - Jerk_Joints[j][idx]);
        }
        return u;
    };

    auto deriv = [](const State9& x, const std::array<double, 3>& u) -> State9 {
        return {x[3], x[4], x[5], x[6], x[7], x[8], u[0], u[1], u[2]};
    };

    State9 x_state{};
    for (int j = 0; j < 3; ++j) {
        x_state[j] = Theta[0][j];
        x_state[3 + j] = Vel_Joints[j][0];
        x_state[6 + j] = Acc_Joints[j][0];
    }

    std::vector<State9> x_sim(Nmax + 1);
    x_sim[0] = x_state;

    const int substeps = 50; // fine RK4 substeps per grid interval
    for (int i = 0; i < Nmax; ++i) {
        const double h = dt / substeps;
        double tc = t[i];
        for (int k = 0; k < substeps; ++k) {
            const auto u1 = jerkAt(tc);
            const State9 k1 = deriv(x_state, u1);

            State9 x2{};
            for (int n = 0; n < 9; ++n) x2[n] = x_state[n] + 0.5 * h * k1[n];
            const auto u2 = jerkAt(tc + 0.5 * h);
            const State9 k2 = deriv(x2, u2);

            State9 x3{};
            for (int n = 0; n < 9; ++n) x3[n] = x_state[n] + 0.5 * h * k2[n];
            const State9 k3 = deriv(x3, u2);

            State9 x4{};
            for (int n = 0; n < 9; ++n) x4[n] = x_state[n] + h * k3[n];
            const auto u4 = jerkAt(tc + h);
            const State9 k4 = deriv(x4, u4);

            for (int n = 0; n < 9; ++n)
                x_state[n] += (h / 6.0) * (k1[n] + 2.0 * k2[n] + 2.0 * k3[n] + k4[n]);
            tc += h;
        }
        x_sim[i + 1] = x_state;
    }

    double max_discretization_error = 0.0;
    for (int i = 0; i <= Nmax; ++i) {
        State9 x_opt_i{};
        for (int j = 0; j < 3; ++j) {
            x_opt_i[j] = Theta[i][j];
            x_opt_i[3 + j] = Vel_Joints[j][i];
            x_opt_i[6 + j] = Acc_Joints[j][i];
        }
        for (int n = 0; n < 9; ++n) {
            max_discretization_error =
                std::max(max_discretization_error, std::fabs(x_opt_i[n] - x_sim[i][n]));
        }
    }

    // JERK Metrics Calculation
    std::array<double, 3> peakAbsJerk{};
    std::array<double, 3> rmsJerk{};
    double peakAbsOverall = 0.0;
    double sumSqAll = 0.0, sumSq, v;

    for (int j = 0; j < 3; ++j) {
        sumSq = 0.0;
        for (int i = 0; i <= Nmax; ++i) {
            v = Jerk_Joints[j][i];
            peakAbsJerk[j] = std::max(peakAbsJerk[j], std::fabs(v));
            sumSq += v * v;
            sumSqAll += v * v;
        }
        rmsJerk[j] = std::sqrt(sumSq / (Nmax + 1));
        peakAbsOverall = std::max(peakAbsOverall, peakAbsJerk[j]);
    }
    const double rmsOverall = std::sqrt(sumSqAll / (3 * (Nmax + 1)));

    std::printf("Time taken: %lf seconds\n", avgSeconds);
    std::printf("T_total = %.4f s\n", T_total);
    std::printf("Maximum Discretization Error: %e\n", max_discretization_error);

    std::printf("\n--- Jerk Metrics ---\n");
    std::printf("Peak Absolute Jerk (rad/s^3): J1 = %.4f | J2 = %.4f | J3 = %.4f\n", peakAbsJerk[0], peakAbsJerk[1], peakAbsJerk[2]);
    std::printf("Overall Peak Absolute Jerk:   %.4f rad/s^3\n", peakAbsOverall);
    std::printf("RMS Jerk (rad/s^3):           J1 = %.4f | J2 = %.4f | J3 = %.4f\n", rmsJerk[0], rmsJerk[1], rmsJerk[2]);
    std::printf("Overall RMS Jerk:             %.4f rad/s^3\n\n", rmsOverall);

    const int savedStdout = dup(fileno(stdout));
    std::freopen((std::string("output") + ".txt").c_str(), "w", stdout);

    std::printf("Time taken: %lf seconds\n", avgSeconds);
    std::printf("T_total = %.4f s\n", T_total);
    std::printf("Maximum Discretization Error: %e\n", max_discretization_error);

    std::printf("\n--- Jerk Metrics ---\n");
    std::printf("Peak Absolute Jerk (rad/s^3): J1 = %.4f | J2 = %.4f | J3 = %.4f\n", peakAbsJerk[0], peakAbsJerk[1], peakAbsJerk[2]);
    std::printf("Overall Peak Absolute Jerk:   %.4f rad/s^3\n", peakAbsOverall);
    std::printf("RMS Jerk (rad/s^3):           J1 = %.4f | J2 = %.4f | J3 = %.4f\n", rmsJerk[0], rmsJerk[1], rmsJerk[2]);
    std::printf("Overall RMS Jerk:             %.4f rad/s^3\n\n", rmsOverall);

    std::fflush(stdout);
    dup2(savedStdout, fileno(stdout));
    close(savedStdout);

    // Write results to CSV 
    std::ofstream out((std::string("trajectory_result") + ".csv").c_str());
    out.precision(10);
    for (const auto& row : result) {
        out << row[0] << "," << row[1] << "," << row[2] << "," << row[3] << "," << row[4] << "," << row[5] << "," << row[6] << "," << row[7] << "," << row[8] << "\n";
    }
    out.close();
    std::printf("Wrote trajectory_result.csv (%d rows)\n", Nmax + 1);

    return(0);
}

int main() {

    //VARIABLE PARAMETERS
    const double moveDegreeParam = 20.0; // Step Distance in degrees 
    const double curveAngleParam = 0.9; // Step Height (between 0-1 to curve upwards)
    const double J_limit_ang = 5.0; // Maximum permited jerk value r/s^3

    walk(moveDegreeParam, curveAngleParam, J_limit_ang);

    return 0;
}
