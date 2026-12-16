#include <iostream>
#include <fstream>
#include <cmath>
#include <string>
#include <vector>
#include <iomanip>

double EPS = 1e-6;

double func(double x, int test_num) {
    switch (test_num) {
    case 1:
        return (x - 0.1) * (x - 0.22) * (x - 0.55) * (x - 0.7) * (x - 0.75);
    case 2:
        return sqrt(x + 1.0) - 1.0;
    case 3:
        return 35.0 * pow(x, 3) - 67.0 * pow(x, 2) - 3.0 * x + 3.0;
    case 4:
        return (x - 1.0) * (x - 1.0) * (x - 1.0);
    case 7: { //11
        double s2 = sqrt(2.0);
        double r1 = tan((2.0 * pow(x, 4) - 5.0 * x + 6.0) / 8.0);
        double r2 = atan((7.0 * x * x - 11.0 * x + 1.0 - s2) / (-7.0 * x * x + 11.0 * x + s2));
        return r1 + r2;
    }
    case 8: { //16
        double s2 = sqrt(2.0);
        double r1 = log(2.0 * pow(x, 5) - 7.0 * x + sqrt(11.0));
        double r2 = sinh((-4.0 * x * x - 4.0 * x + 3.0 - 4.0 * s2) / (3.0 * x * x + 3.0 * x + 3.0 * s2));
        return r1 + r2 - 1.0;
    }
    default:
        std::cerr << "Error: Invalid test number (" << test_num << ").\n";
        return 0.0;
    }
}

void vecFunc(double x1, double x2, int test_num, double* F) {
    switch (test_num) {
    case 5: 
        F[0] = x1 * x1 - x2 * x2 - 15.0;
        F[1] = x1 * x2 + 4.0;
        break;
    case 6:
        F[0] = x1 * x1 + x2 * x2 + x1 + x2 - 8.0;
        F[1] = x1 * x1 + x2 * x2 + x1 * x2 - 7.0;
        break;
    case 9: { //11
        double u = x1 * x1 + x2 * x2 - 2.0 * x1;
        double v = x1 * x1 + x2 * x2;
        F[0] = u * u - v / 2.0;
        F[1] = x1 - 0.01 * x2 * x2 - 0.2;
        break;
    }
    case 10: //16
        F[0] = exp(x1 / 2.0) - 2.0 * x2 + 5.0;
        F[1] = x1 * x1 - 3.0 * x2 - 2.0;
        break;
    default:
        F[0] = 0.0;
        F[1] = 0.0;
        break;
    }
}

double dfNumeric(double x, int test_num, double eps = 1e-8) {
    return (func(x + eps, test_num) - func(x, test_num)) / eps;
}

double dfAnalytic(double x, int test_num) {
    switch (test_num) {
    case 1: {
        double p1 = x - 0.1, p2 = x - 0.22, p3 = x - 0.55, p4 = x - 0.7, p5 = x - 0.75;
        return p2 * p3 * p4 * p5 + p1 * p3 * p4 * p5 + p1 * p2 * p4 * p5 + p1 * p2 * p3 * p5 + p1 * p2 * p3 * p4;
    }
    case 2:
        return 1.0 / (2.0 * sqrt(x + 1.0));
    case 3:
        return 105.0 * x * x - 134.0 * x - 3.0;
    case 4:
        return 3.0 * (x - 1.0) * (x - 1.0);
    case 7: {
        double s2 = sqrt(2.0);
        double arg1 = (2.0 * pow(x, 4) - 5.0 * x + 6.0) / 8.0;
        double d_arg1 = (8.0 * pow(x, 3) - 5.0) / 8.0;
        double dr1 = d_arg1 / pow(cos(arg1), 2);

        double u = 7.0 * x * x - 11.0 * x + 1.0 - s2;
        double v = -7.0 * x * x + 11.0 * x + s2;
        double du = 14.0 * x - 11.0;
        double dv = -14.0 * x + 11.0;
        double arg2 = u / v;
        double d_arg2 = (du * v - u * dv) / (v * v);
        double dr2 = d_arg2 / (1.0 + arg2 * arg2);

        return dr1 + dr2;
    }
    case 8: {
        double s2 = sqrt(2.0);
        double arg1 = 2.0 * pow(x, 5) - 7.0 * x + sqrt(11.0);
        double dr1 = (10.0 * pow(x, 4) - 7.0) / arg1;

        double u = -4.0 * x * x - 4.0 * x + 3.0 - 4.0 * s2;
        double v = 3.0 * x * x + 3.0 * x + 3.0 * s2;
        double du = -8.0 * x - 4.0;
        double dv = 6.0 * x + 3.0;
        double arg2 = u / v;
        double d_arg2 = (du * v - u * dv) / (v * v);
        double dr2 = cosh(arg2) * d_arg2;

        return dr1 + dr2;
    }
    default:
        return dfNumeric(x, test_num);
    }
}

void jacobianAnalytic(double x1, double x2, int test_num, double** J) {
    switch (test_num) {
    case 5:
        J[0][0] = 2.0 * x1;
        J[0][1] = -2.0 * x2;
        J[1][0] = x2;
        J[1][1] = x1;
        break;
    case 6:
        J[0][0] = 2.0 * x1 + 1.0;
        J[0][1] = 2.0 * x2 + 1.0;
        J[1][0] = 2.0 * x1 + x2;
        J[1][1] = 2.0 * x2 + x1;
        break;
    case 9: {
        double u = x1 * x1 + x2 * x2 - 2.0 * x1;
        J[0][0] = 4.0 * u * (x1 - 1.0) - x1;
        J[0][1] = 4.0 * u * x2 - x2;
        J[1][0] = 1.0;
        J[1][1] = -0.02 * x2;
        break;
    }
    case 10:
        J[0][0] = 0.5 * exp(x1 / 2.0);
        J[0][1] = -2.0;
        J[1][0] = 2.0 * x1;
        J[1][1] = -3.0;
        break;
    }
}

void jacobianNumeric(double x1, double x2, int test_num, double** J, double h = 1e-8) {
    double* F0 = new double[2];
    double* F1 = new double[2];
    double* F2 = new double[2];

    vecFunc(x1, x2, test_num, F0);
    vecFunc(x1 + h, x2, test_num, F1);
    vecFunc(x1, x2 + h, test_num, F2);

    J[0][0] = (F1[0] - F0[0]) / h;
    J[0][1] = (F2[0] - F0[0]) / h;
    J[1][0] = (F1[1] - F0[1]) / h;
    J[1][1] = (F2[1] - F0[1]) / h;

    delete[] F0;
    delete[] F1;
    delete[] F2;
}

int localizeRoots(double a, double b, int n, int test_num, double**& bounds) {
    double step = (b - a) / n;

    double* tempL = new double[n + 1];
    double* tempR = new double[n + 1];
    int count = 0;

    for (int i = 0; i < n; ++i) {
        double x1 = a + i * step;
        double x2 = (i == n - 1) ? b : a + (i + 1) * step;

        double f1 = func(x1, test_num);
        double f2 = func(x2, test_num);

        if (fabs(f1) < 1e-14) {
            tempL[count] = (x1 - step / 2.0 < a) ? a : x1 - step / 2.0;
            tempR[count] = (x1 + step / 2.0 > b) ? b : x1 + step / 2.0;
            count++;
        }
        else if (fabs(f2) >= 1e-14 && f1 * f2 < 0.0) {
            tempL[count] = x1;
            tempR[count] = x2;
            count++;
        }
    }

    if (fabs(func(b, test_num)) < 1e-14) {
        tempL[count] = b - step / 2.0;
        tempR[count] = b;
        count++;
    }

    bounds = new double* [count];
    for (int i = 0; i < count; ++i) {
        bounds[i] = new double[2];
        bounds[i][0] = tempL[i];
        bounds[i][1] = tempR[i];
    }

    delete[] tempL;
    delete[] tempR;
    return count;
}

double bisection(double a, double b, int test_num, int& iterations) {
    iterations = 0;
    double c = a;

    while ((b - a) >= 2.0 * EPS) {
        iterations++;
        c = (a + b) / 2.0;

        if (fabs(func(c, test_num)) < 1e-15) {
            break;
        }
        else if (func(a, test_num) * func(c, test_num) < 0.0) {
            b = c;
        }
        else {
            a = c;
        }
    }
    return (a + b) / 2.0;
}

double NewtonClassic(double x0, double a, double b, int test_num, int& iterations, std::string& status, int max_iter = 100) {
    iterations = 0;
    double x_curr = x0;
    double x_next = x0;
    status = "Converged";

    double* history = new double[max_iter + 1];
    history[0] = x0;

    while (true) {
        iterations++;
        double fx = func(x_curr, test_num);
        double dfx = dfAnalytic(x_curr, test_num);

        if (std::isnan(fx) || std::isnan(dfx) || fabs(dfx) < 1e-14) {
            status = "Error (NaN or zero derivative)";
            break;
        }

        x_next = x_curr - fx / dfx;

        if (x_next < a || x_next > b) {
            status = "Out of bounds [" + std::to_string(a) + "; " + std::to_string(b) + "] at step " + std::to_string(iterations) + " -> x = " + std::to_string(x_next);
            break;
        }

        if (fabs(x_next - x_curr) <= EPS) {
            status = "Converged to x = " + std::to_string(x_next);
            break;
        }

        bool cycle_detected = false;
        for (int prev = 0; prev < iterations; ++prev) {
            if (fabs(x_next - history[prev]) < 1e-12) {
                int cycle_len = iterations - prev;
                status = "Cycled with period = " + std::to_string(cycle_len) +
                    " (returned to x[" + std::to_string(prev) + "] = " + std::to_string(x_next) +
                    " at step " + std::to_string(iterations) + ")";
                cycle_detected = true;
                break;
            }
        }
        if (cycle_detected) {
            break;
        }

        if (iterations >= max_iter) {
            status = "Slow convergence / Diverged (max iterations " + std::to_string(max_iter) + " reached)";
            break;
        }

        history[iterations] = x_next;
        x_curr = x_next;
    }

    delete[] history;
    return x_next;
}

double NewtonModified(double a, double b, int test_num, int& iterations, bool use_analytic = false, int max_iter = 100) {
    iterations = 0;

    double fa = func(a, test_num);
    double fb = func(b, test_num);
    double x_curr = (fabs(fa - fb) > 1e-14) ? (fa * b - fb * a) / (fa - fb) : (a + b) / 2.0;
    if (test_num == 4) {
        x_curr = 0.0;  // for test 4: (x - 1)^3 = 0
    }
    double x_next = x_curr;

    double left = a;
    double right = b;

    while (true) {
        iterations++;
        double fx = func(x_curr, test_num);
        double dfx = dfNumeric(x_curr, test_num);
        if (use_analytic) {
            dfx = dfAnalytic(x_curr, test_num);
        }

        if (func(left, test_num) * fx < 0.0) {
            right = x_curr;
        }
        else {
            left = x_curr;
        }

        if (fabs(dfx) < 1e-12) {
            x_next = (left + right) / 2.0;
        }
        else {
            x_next = x_curr - fx / dfx;
        }

        //If out of limits - bisection
        if (x_next < left || x_next > right) {
            x_next = (left + right) / 2.0;
        }

        if (fabs(x_next - x_curr) <= EPS || iterations > max_iter) {
            break;
        }
        x_curr = x_next;
    }
    return x_next;
}

bool newtonSystem(double* sol, double L1, double L2, int test_num, int& iterations, bool use_analytic = false, int max_iter = 100) {
    iterations = 0;
    double x1 = sol[0];
    double x2 = sol[1];

    double* F = new double[2];
    double** J = new double* [2];
    J[0] = new double[2];
    J[1] = new double[2];

    bool converged = false;

    while (iterations < max_iter) {
        iterations++;
        vecFunc(x1, x2, test_num, F);

        if (use_analytic) {
            jacobianAnalytic(x1, x2, test_num, J);
        }
        else {
            jacobianNumeric(x1, x2, test_num, J);
        }

        double det = J[0][0] * J[1][1] - J[0][1] * J[1][0];
        if (fabs(det) < 1e-14) {
            break; //Jacobi matrix is singular
        }

        double dx1 = -(J[1][1] * F[0] - J[0][1] * F[1]) / det;
        double dx2 = -(-J[1][0] * F[0] + J[0][0] * F[1]) / det;

        double x1_next = x1 + dx1;
        double x2_next = x2 + dx2;

        if (fabs(x1_next) > L1 || fabs(x2_next) > L2) {
            break;
        }

        double diff = std::max(fabs(x1_next - x1), fabs(x2_next - x2));     //max(|dx1|, |dx2|) <= EPS
        x1 = x1_next;
        x2 = x2_next;

        if (diff <= EPS) {
            vecFunc(x1, x2, test_num, F);
            if (fmax(fabs(F[0]), fabs(F[1])) <= EPS) {
                converged = true;
                break;
            }
        }
    }

    sol[0] = x1;
    sol[1] = x2;

    delete[] F;
    delete[] J[0];
    delete[] J[1];
    delete[] J;

    return converged;
}

void buildConvergenceGrid(double L1, double L2, int N, int test_num, std::string filename) {
    std::ofstream out(filename);
    double h1 = (2.0 * L1) / N;
    double h2 = (2.0 * L2) / N;

    double* sol = new double[2];

    for (int i = 0; i <= N; ++i) {
        double x1_0 = -L1 + i * h1;
        for (int j = 0; j <= N; ++j) {
            double x2_0 = -L2 + j * h2;
            int iters = 0;
            sol[0] = x1_0;
            sol[1] = x2_0;
            bool ok = newtonSystem(sol, L1, L2, test_num, iters, true, 30);
            out << x1_0 << " " << x2_0 << " " << (ok ? iters : -1) << "\n";
        }
    }

    delete[] sol;
    out.close();
}

int main() {
    int test_num;
    std::cout << "Input test number: ";
    std::cin >> test_num;

    bool is_system = (test_num == 5 || test_num == 6 || test_num == 9 || test_num == 10);

    if (!is_system) {
        // 1 -> 0, 2 -> 1, 3 -> 2, 4 -> 3, 7 -> 4, 8 -> 5
        int idx = (test_num <= 4) ? (test_num - 1) : (test_num - 3);
        double intervals[6][2] = {
        {0.0, 1.0},   // Test 1
        {-1.0, 10.0}, // Test 2
        {0.0, 1.0},   // Test 3
        {-2.0, 2.0},  // Test 4
        {0.0, 1.0},   // Test 7 (Var 11)
        {-1.0, 0.0}   // Test 8 (Var 16)
        };

        int N = 100;
        double demo_x0[4] = { 0.4, 8.0, 0.0, 0.0 };

        double** bounds = nullptr;

        int roots_count = localizeRoots(intervals[idx][0], intervals[idx][1], N, test_num, bounds);

        std::cout << "\nTest " << test_num << " [" << intervals[idx][0] << "; " << intervals[idx][1] << "]\n";
        std::cout << "Localization segments: " << roots_count << "\n\n";
        std::cout << std::fixed << std::setprecision(7);

        for (int i = 0; i < roots_count; ++i) {
            int iter_bis = 0;
            int iter_newt_an = 0;
            int iter_newt_num = 0;

            double root_bis = bisection(bounds[i][0], bounds[i][1], test_num, iter_bis);
            double root_newt_num = NewtonModified(bounds[i][0], bounds[i][1], test_num, iter_newt_num);
            double root_newt_analytic = NewtonModified(bounds[i][0], bounds[i][1], test_num, iter_newt_an, true);

            std::cout << "Root " << i + 1 << " [" << bounds[i][0] << "; " << bounds[i][1] << "]:\n";
            std::cout << " Bisection: x = " << root_bis << ", iterations = " << iter_bis << "\n";
            std::cout << "  Err |f(x)|:  " << std::scientific << fabs(func(root_bis, test_num)) << std::fixed << "\n";
            std::cout << " Newton_numeric:   x = " << root_newt_num << ", iterations = " << iter_newt_num << "\n";
            std::cout << "  Err |f(x)|:  " << std::scientific << fabs(func(root_newt_num, test_num)) << std::fixed << "\n";
            std::cout << " Newton_analytic:   x = " << root_newt_analytic << ", iterations = " << iter_newt_an << "\n";
            std::cout << "  Err |f(x)|:  " << std::scientific << fabs(func(root_newt_analytic, test_num)) << std::fixed << "\n\n";
        }

        double x0 = demo_x0[idx];

        int iter_classic = 0;
        std::string status;

        double res_classic = NewtonClassic(x0, intervals[idx][0], intervals[idx][1], test_num, iter_classic, status);
        std::cout << "Classic Newton:  status = " << status << " (iterations = " << iter_classic << ")\n";

        for (int i = 0; i < roots_count; ++i) {
            delete[] bounds[i];
        }
        delete[] bounds;
    }
    else { //System
        double L1 = 10.0, L2 = 10.0;
        double* sol_analytic = new double[2];
        double* sol_numeric = new double[2];

        double guesses_5[2][2] = { {3.0, -2.0}, {-3.0, 2.0} };
        double guesses_6[4][2] = { {-2.5, 1.5}, {1.5, -2.5}, {0.5, 2.5}, {2.5, 0.5} };
        double guesses_9[2][2] = { {0.2, 1.0}, {0.2, -1.0} };
        double guesses_10[1][2] = { {-3.0, 2.5} };

        int num_roots = 0;

        if (test_num == 5 || test_num == 9) num_roots = 2;
        else if (test_num == 6) num_roots = 4;
        else if (test_num == 10) num_roots = 1;

        std::cout << std::fixed << std::setprecision(7);

        for (int k = 0; k < num_roots; ++k) {
            int iter_an = 0;
            int iter_num = 0;
            if (test_num == 5) {
                sol_analytic[0] = guesses_5[k][0];
                sol_analytic[1] = guesses_5[k][1];
            }
            else if (test_num == 6) {
                sol_analytic[0] = guesses_6[k][0];
                sol_analytic[1] = guesses_6[k][1];
            }
            else if (test_num == 9) {
                sol_analytic[0] = guesses_9[k][0];
                sol_analytic[1] = guesses_9[k][1];
            }
            else {
                sol_analytic[0] = guesses_10[k][0];
                sol_analytic[1] = guesses_10[k][1];
            }

            sol_numeric[0] = sol_analytic[0];
            sol_numeric[1] = sol_analytic[1];

            std::cout << "\nInitial guess (" << sol_analytic[0] << ", " << sol_analytic[1] << "):\n";

            bool converged_an = newtonSystem(sol_analytic, L1, L2, test_num, iter_an, true, 100);
            bool converged_num = newtonSystem(sol_numeric, L1, L2, test_num, iter_num, false, 100);

            if (converged_an) {
                std::cout << "  Analytic Jacobian: (" << sol_analytic[0] << ", " << sol_analytic[1]
                    << ") | iterations = " << iter_an << "\n";
            }
            if (converged_num) {
                std::cout << "  Numeric Jacobian:  (" << sol_numeric[0] << ", " << sol_numeric[1]
                    << ") | iterations = " << iter_num << "\n";
            }
        }
        std::string filename = "convergence_grid" + std::to_string(test_num) + ".txt";
        buildConvergenceGrid(L1, L2, 100, test_num, filename);

        delete[] sol_analytic;
        delete[] sol_numeric;
    }

    return 0;
}