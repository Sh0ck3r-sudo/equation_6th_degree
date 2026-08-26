#define _USE_MATH_DEFINES
#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <windows.h>

using namespace std;

const double EPS      = 1e-15;
const int    MAX_ITER = 2000;

// ─── Прототипы ────────────────────────────────────────────────────────────────
double              line_eq(double m, double k);
 vector<double> viet(double a, double b, double c);
 vector<double> cardano(double a, double b, double c, double d);
 vector<double> horner(const  vector<double>& coeffs, double r);
 vector<double> solveEquation(const  vector<double>& coeffs);
 vector<double> inputCoefficients(int degree);
double              evaluate(const  vector<double>& coeffs, double x);
double              cleanRoot(double x);
double              lagrangeBound(const  vector<double>& coeffs);
double              firstDerivative(const  vector<double>& coeffs, double x);
double              secondDerivative(const  vector<double>& coeffs, double x);
double              newtonMethod(const  vector<double>& coeffs);
double              chordMethod(const  vector<double>& coeffs);
double              combinedMethod(const  vector<double>& coeffs);
bool                findInterval(const  vector<double>& coeffs,
                                 double& a, double& b, double& fa, double& fb);
void waitForEnter();
void printRoots(const vector<double>& roots);
void printMenu();
void printHeader();

// ─── UI ───────────────────────────────────────────────────────────────────────
// Отображение шапки
void printHeader() {
    cout << "╔══════════════════════════════════════════════════════════════════╗\n";
     cout << "║     ПРОГРАММА ДЛЯ РЕШЕНИЯ УРАВНЕНИЙ ДО 6 СТЕПЕНИ ВКЛЮЧИТЕЛЬНО    ║\n";
     cout << "╚══════════════════════════════════════════════════════════════════╝\n\n";
}

// Отображение менню
void printMenu() {
     cout << "┌────────────────────────────────────────────────────────────────┐\n";
     cout << "│                              МЕНЮ                              │\n";
     cout << "├────────────────────────────────────────────────────────────────┤\n";
     cout << "│  1. Решить уравнение                                           │\n";
     cout << "│  0. Выход                                                      │\n";
     cout << "└────────────────────────────────────────────────────────────────┘\n";
     cout << "Выберите действие (0-1): ";
}

// Ввод коэффициентов
 vector<double> inputCoefficients(int degree) {
     vector<double> coeffs(degree + 1);
     cout << "\n┌────────────────────────────────────────────────────────────────┐\n";
     cout << "│              ВВОД КОЭФФИЦИЕНТОВ УРАВНЕНИЯ                      │\n";
     cout << "└────────────────────────────────────────────────────────────────┘\n\n";
    for (int i = 0; i <= degree; i++) {
        if (i == 0)  cout << "  a" << i << " (x^" << degree << "): ";
        else         cout << "  a" << i << " (x^" << degree - i << "): ";
         cin >> coeffs[i];
    }
    return coeffs;
}

// Вывод корней
void printRoots(const  vector<double>& roots) {
     vector<double> clean;
     cout << "\n┌──────────────────────────────────────────────────────────────────┐\n";
     cout << "│                         НАЙДЕННЫЕ КОРНИ                          │\n";
     cout << "├──────────────────────────────────────────────────────────────────┤\n";
    if (roots.empty()) {
         cout << "│  Корни не найдены!                                               │\n";
    } else {
        for (size_t i = 0; i < roots.size(); i++) {
            if (! isnan(roots[i]) &&  isfinite(roots[i])) {
                double cleani = cleanRoot(roots[i]);
                clean.push_back(cleani);
                if (clean[i] == clean[i-1]) continue;
                 cout << "│  x" << i+1 << " = " <<  left <<  setw(30)
                          <<  fixed <<  setprecision(10) << cleani
                          << "                             │\n";
            }
        }
    }
     cout << "└──────────────────────────────────────────────────────────────────┘\n";
}

// Ожидание 
void waitForEnter() {
     cin.ignore(10000, '\n');
     cin.get();
}

// ─── Математика ───────────────────────────────────────────────────────────────
// Линейное уравнение
double line_eq(double m, double k) { return -k / m; }

 vector<double> viet(double a, double b, double c) {
     vector<double> roots;
    double D = b*b - 4*a*c;
    if (D > EPS) {
        roots.push_back((-b + sqrt(D)) / (2*a));
        roots.push_back((-b - sqrt(D)) / (2*a));
    } else if ( abs(D) <= EPS) {
        roots.push_back(-b / (2*a));
    }
    return roots;
}

// Метод Кардано
 vector<double> cardano(double a, double b, double c, double d) {
     vector<double> roots;
    double p = (3*a*c - b*b) / (3*a*a);
    double q = (2*b*b*b - 9*a*b*c + 27*a*a*d) / (27*a*a*a);
    double D = q*q/4.0 + p*p*p/27.0;
    double shift = b / (3.0*a);

    if (D > EPS) {
        double u = cbrt(-q/2.0 +  sqrt(D));
        double v = cbrt(-q/2.0 -  sqrt(D));
        roots.push_back(u + v - shift);
    } else if ( abs(D) <= EPS) {
        double u = cbrt(-q/2.0);
        roots.push_back(2*u - shift);
        roots.push_back(-u - shift);
    } else {
        double r   =  sqrt(-p*p*p/27.0);
        double arg = ( max)(-1.0, ( min)(1.0, -q/(2.0*r)));
        double phi =  acos(arg);
        double m   = 2.0* sqrt(-p/3.0);
        for (int k = 0; k < 3; ++k)
            roots.push_back(m* cos((phi + 2*M_PI*k)/3) - shift);
    }
    return roots;
}

// Схема Горнера
 vector<double> horner(const  vector<double>& coeffs, double r) {
     vector<double> nc(coeffs.size() - 1);
    nc[0] = coeffs[0];
    for (size_t i = 1; i < nc.size(); i++)
        nc[i] = coeffs[i] + nc[i-1]*r;
    return nc;
}

// Значение функции
double evaluate(const  vector<double>& coeffs, double x) {
    double result = 0.0;
    for (double c : coeffs) result = result*x + c;
    return result;
}

// Очистка корней от погрешностей
double cleanRoot(double x) {
    double eps = 1e-3;

    if ( isnan(x) || ! isfinite(x)) return x;

    if ( abs(x) < eps) { return 0.000000000; }
    
    double nearestInt =  round(x);
    if ( abs(x - nearestInt) < eps) return nearestInt;
    
    double nearestHalf =  round(x * 2.0) / 2.0;
    if ( abs(x - nearestHalf) < eps) return nearestHalf;
    
    double nearestQuarter =  round(x * 4.0) / 4.0;
    if ( abs(x - nearestQuarter) < eps) return nearestQuarter;
    
    return x;
}

// Первая производная
double firstDerivative(const vector<double>& coeffs, double x) {
    double result = 0.0;
    int n = (int)coeffs.size() - 1;
    for (int i = 0; i < n; ++i)
        result = result*x + coeffs[i]*(n-i);
    return result;
}

// Вторая производная
double secondDerivative(const vector<double>& coeffs, double x) {
    double result = 0.0;
    int n = (int)coeffs.size() - 1;
    for (int i = 0; i < n-1; ++i)
        result = result*x + coeffs[i]*(n-i)*(n-i-1);
    return result;
}

// Оценка Лагранжа
double lagrangeBound(const  vector<double>& coeffs) {
    double A = fabs(coeffs[0]);
    if (A < 1e-15) return 1000.0;
    double mx = 0.0;
    for (size_t i = 1; i < coeffs.size(); i++)
        mx = ( max)(mx, fabs(coeffs[i]) / A);
    return 1.0 + mx;
}

// Поиск интервала
bool findInterval(const  vector<double>& coeffs,
                  double& a, double& b, double& fa, double& fb)
{
    double R    = lagrangeBound(coeffs);
    double step = R / 100000.0;

    double x1        = -R;
    double f1        = evaluate(coeffs, x1);
    double prevAbsF  =  abs(f1);
    double xMinF     = x1;
    double minF      =  abs(f1);

    for (double x2 = -R + step; x2 <= R + step; x2 += step) {
        double f2    = evaluate(coeffs, x2);
        double absF2 =  abs(f2);

        if (f1 * f2 < 0) {
            a = x1; b = x2; fa = f1; fb = f2;
            return true;
        }

        if (absF2 < EPS) {
            a = x2 - step; b = x2 + step;
            fa = evaluate(coeffs, a);
            fb = evaluate(coeffs, b);
            return true;
        }

        if (absF2 < minF) { minF = absF2; xMinF = x2; }

        if (absF2 > prevAbsF * 1.001 && minF < 1e-3) {
            a = xMinF - step * 2;
            b = xMinF + step * 2;
            fa = evaluate(coeffs, a);
            fb = evaluate(coeffs, b);
            if (fa * fb <= 0 || minF < 1e-6) return true;
            minF = absF2; xMinF = x2;
        }

        prevAbsF = absF2;
        x1 = x2; f1 = f2;
    }
    return false;
}

// Метод хорд
double chordMethod(const  vector<double>& coeffs) {
    double a, b, fa, fb;
    if (!findInterval(coeffs, a, b, fa, fb)) return NAN;

    double x = a, x_prev = a;
    for (int iter = 0; iter < MAX_ITER; iter++) {
        x =  abs(fb - fa) < EPS ? (a + b) / 2.0
                                    : (a*fb - b*fa) / (fb - fa);
        double fx = evaluate(coeffs, x);
        if ( abs(fx) < EPS ||  abs(x - x_prev) < EPS) return x;
        if (fa * fx <= 0) { b = x; fb = fx; } else { a = x; fa = fx; }
        x_prev = x;
    }
    return x;
}

// Метод касательных
double newtonMethod(const  vector<double>& coeffs) {
    double a, b, fa, fb;
    if (!findInterval(coeffs, a, b, fa, fb)) return NAN;

    double mid   = (a + b) / 2.0;
    double f2mid = secondDerivative(coeffs, mid);
    double xn    = (fa * f2mid > 0) ? a : (fb * f2mid > 0) ? b : mid;
    double x0;
    int iter = 0;
    do {
        iter++; x0 = xn;
        double fx   = evaluate(coeffs, xn);
        double dfx  = firstDerivative(coeffs, xn);
        double xnew =  abs(dfx) < EPS ? (a + b) / 2.0 : xn - fx/dfx;
        if (xnew < a || xnew > b) xnew = (a + b) / 2.0;
        double fn = evaluate(coeffs, xnew);
        if (fa * fn <= 0) { b = xnew; fb = fn; } else { a = xnew; fa = fn; }
        xn = xnew;
    } while ( abs(xn - x0) > EPS &&  abs(evaluate(coeffs, xn)) > EPS
             && iter < MAX_ITER);
    return xn;
}

// Комбинированный метод
double combinedMethod(const  vector<double>& coeffs) {
    double a, b, fa, fb;
    if (!findInterval(coeffs, a, b, fa, fb)) return NAN;

    double xn = (a + b) / 2.0, xprev = xn;
    for (int iter = 0; iter < MAX_ITER; iter++) {
        double xc  = (a*fb - b*fa) / (fb - fa);
        double fc  = evaluate(coeffs, xc);
        double dfc = firstDerivative(coeffs, xc);
        xn =  abs(dfc) < EPS ? xc : xc - fc/dfc;
        double fx = evaluate(coeffs, xn);
        if ( abs(fx) < EPS || (iter > 0 &&  abs(xn - xprev) < EPS))
            return xn;
        if (fa * fx <= 0) { b = xn; fb = fx; } else { a = xn; fa = fx; }
        xprev = xn;
    }
    return xn;
}

// ─── Поиск корней ─────────────────────────────────────────────────────────
 vector<double> solveEquation(const  vector<double>& coeffs) {
     vector<double> roots;
     vector<double> temp = coeffs;

    while (temp.size() > 1) {
        int deg = (int)temp.size() - 1;

        if (deg >= 6) {
            double r = combinedMethod(temp);
            if (! isnan(r)) { roots.push_back(r); temp = horner(temp, r); }
            else break;
        } else if (deg == 5) {
            double r = chordMethod(temp);
            if (! isnan(r)) { roots.push_back(r); temp = horner(temp, r); }
            else break;
        } else if (deg == 4) {
            double r = newtonMethod(temp);
            if (! isnan(r)) { roots.push_back(r); temp = horner(temp, r); }
            else break;
        } else if (deg == 3) {
            auto r = cardano(temp[0], temp[1], temp[2], temp[3]);
            roots.insert(roots.end(), r.begin(), r.end());
            break;
        } else if (deg == 2) {
            auto r = viet(temp[0], temp[1], temp[2]);
            roots.insert(roots.end(), r.begin(), r.end());
            break;
        } else {
            roots.push_back(line_eq(temp[0], temp[1]));
            break;
        }
    }

    if (roots.empty() && temp.size() == 1) {
        if ( abs(temp[0]) < EPS)  cout << "\nx - любое число\n";
        else  cout << "\nКорней нет\n";
    }

    return roots;
}

// ─── Главная функция ─────────────────────────────────────────────────────────────────────
int main() {
    int choice;
    while (true) {
        system("cls");
        printHeader();
        printMenu();

        if (!( cin >> choice)) {
             cin.clear();
             cin.ignore(10000, '\n');
             cout << "\nОшибка: введите число!\n";
             cout << "Нажмите Enter...";
             cin.get();
            continue;
        }

        if (choice == 0) {
            system("cls");
             cout << "╔══════════════════════════════════════════════════════════════════╗\n";
             cout << "║              Спасибо за использование программы!                 ║\n";
             cout << "║                         До свидания!                             ║\n";
             cout << "╚══════════════════════════════════════════════════════════════════╝\n";
            break;
        }

        if (choice == 1) {
            system("cls");
            printHeader();

            int degree;
             cout << "┌────────────────────────────────────────────────────────────────┐\n";
             cout << "│                    ВВОД СТЕПЕНИ УРАВНЕНИЯ                      │\n";
             cout << "└────────────────────────────────────────────────────────────────┘\n\n";
             cout << "  Введите степень уравнения (0-6): ";

            if (!( cin >> degree) || degree < 0 || degree > 6) {
                 cin.clear();
                 cin.ignore(10000, '\n');
                 cout << "\nОшибка: введите корректную степень уравнения.\n";
                 cout << "Нажмите Enter...";
                 cin.get();
                continue;
            }

             vector<double> coeffs = inputCoefficients(degree);
             vector<double> roots  = solveEquation(coeffs);

            if (degree != 0) printRoots(roots);

             cout << "\nНажмите Enter, чтобы продолжить...";
             cin.ignore(10000, '\n');
             cin.get();
            continue;
        }

         cout << "\nОшибка: неверный выбор.\n";
         cout << "Нажмите Enter...";
         cin.ignore(10000, '\n');
         cin.get();
    }
    return 0;
}
