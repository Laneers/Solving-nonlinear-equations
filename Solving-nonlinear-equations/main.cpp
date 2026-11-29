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
    default:
        std::cerr << "Error: Invalid test number (" << test_num << ").\n";
        return 0.0;
    }
}

double df(double x, int test_num, double eps = 1e-8) {
    return (func(x + eps, test_num) - func(x, test_num)) / eps;
}

double df_analytic(double x, int test_num) {
    switch (test_num) {
    case 1: {
        double p1 = x - 0.1, p2 = x - 0.22, p3 = x - 0.55, p4 = x - 0.7, p5 = x - 0.75;
        return p2 * p3 * p4 * p5 + p1 * p3 * p4 * p5 + p1 * p2 * p4 * p5 + p1 * p2 * p3 * p5 + p1 * p2 * p3 * p4;
    }
    case 2:
        return 1.0 / (2.0 * sqrt(x + 1.0));
    case 3:
        return 105.0 * x * x - 134.0 * x - 3.0;
    default:
        return df(x, test_num);
    }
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

double NewtonClassic(double x0, double a, double b, int test_num, int& iterations, std::string& status) {
    iterations = 0;
    double x_curr = x0;
    double x_next = x0;
    status = "Converged";

    while (true) {
        iterations++;
        double fx = func(x_curr, test_num);
        double dfx = df_analytic(x_curr, test_num);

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

        if (iterations >= 100) {
            status = "Cycled / Diverged (max iterations 100 reached)";
            break;
        }

        x_curr = x_next;
    }
    return x_next;
}

double NewtonModified(double a, double b, int test_num, int& iterations) {
    iterations = 0;

    double fa = func(a, test_num);
    double fb = func(b, test_num);
    double x_curr = (fabs(fa - fb) > 1e-14) ? (fa * b - fb * a) / (fa - fb) : (a + b) / 2.0;
    double x_next = x_curr;

    double left = a;
    double right = b;

    while (true) {
        iterations++;
        double fx = func(x_curr, test_num);
        double dfx = df(x_curr, test_num);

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

        if (fabs(x_next - x_curr) <= EPS || iterations > 1000) {
            break;
        }
        x_curr = x_next;
    }
    return x_next;
}

int main() {
    int test_num;
    std::cout << "Input test number: ";
    std::cin >> test_num;

    int idx = test_num - 1;
    double intervals[3][2] = { {0.0, 1.0}, {-1.0, 10.0}, {0.0, 1.0}};

    int N = 100;
    double demo_x0[3] = { 0.4, 8.0, 0.0 };

    double** bounds = nullptr;

    int roots_count = localizeRoots(intervals[idx][0], intervals[idx][1], N, test_num, bounds);

    std::cout << "\nTest " << test_num << " [" << intervals[idx][0] << "; " << intervals[idx][1] << "]\n";
    std::cout << "Localization segments: " << roots_count << "\n\n";
    std::cout << std::fixed << std::setprecision(7);

    for (int i = 0; i < roots_count; ++i) {
        int iter_bis = 0;
        int iter_newt = 0;

        double root_bis = bisection(bounds[i][0], bounds[i][1], test_num, iter_bis);
        double root_newt = NewtonModified(bounds[i][0], bounds[i][1], test_num, iter_newt);

        std::cout << "Root " << i + 1 << " [" << bounds[i][0] << "; " << bounds[i][1] << "]:\n";
        std::cout << " Bisection: x = " << root_bis << ", iterations = " << iter_bis << "\n";
        std::cout << "  Err |f(x)|:  " << std::scientific << fabs(func(root_bis, test_num)) << std::fixed << "\n";
        std::cout << " Newton:   x = " << root_newt << ", iterations = " << iter_newt << "\n";
        std::cout << "  Err |f(x)|:  " << std::scientific << fabs(func(root_newt, test_num)) << std::fixed << "\n\n";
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

    return 0;
}