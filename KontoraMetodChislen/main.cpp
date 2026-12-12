#include <iostream>
#include <cmath>
#include <Windows.h>

using namespace std;

const int N = 4;
double T_time[N] = { 0.0, 1.0, 2.0, 3.0 };
double values[N] = { 2.0, 8.0, 10.0, 8.0 };
double coef[N]; //Ньютон

//многочлен Ньютона
void buildNewton() {
    double diff[N][N];

    for (int i = 0; i < N; ++i) {
        diff[i][0] = values[i];
    }

    //таблицa разделённых разностей
    for (int j = 1; j < N; ++j) {
        for (int i = 0; i < N - j; ++i) {
            diff[i][j] = (diff[i + 1][j - 1] - diff[i][j - 1]) / (T_time[i + j] - T_time[i]);
        }
    }

    //cохраняем верхнюю диагональ в массив
    for (int j = 0; j < N; ++j) {
        coef[j] = diff[0][j];
    }
}

//вычисление многочлена е(t) в точке t
double evaluateNewton(double t) {
    double res = coef[0];
    double term = 1.0;
    for (int i = 1; i < N; ++i) {
        term *= (t - T_time[i - 1]);
        res += coef[i] * term;
    }
    return res;
}

//функция уравнения е(t) - пдк = 0
double f(double t, double pdk) {
    return evaluateNewton(t) - pdk;
}

//метод трапеций для интеграла[a, b] при n разбиениях
double trapezoidal(double a, double b, int n) {
    double h = (b - a) / n;
    double sum = 0.5 * (evaluateNewton(a) + evaluateNewton(b));
    for (int i = 1; i < n; ++i) {
        sum += evaluateNewton(a + i * h);
    }
    return sum * h;
}

int main() {
    SetConsoleCP(65001);
    SetConsoleOutputCP(65001);

    double PDK = 9.0;

    cout << "ЗАДАНИЕ 1: Многочлен Ньютона\n" << endl;
    buildNewton();

    cout << "Коэффы Ньютона: ";
    for (int i = 0; i < N; ++i) {
        cout << coef[i] << " ";
    }
    cout << endl;

    double t_test = 1.5;
    cout << "Уровень загрязнения при t = " << t_test << " ч: "
        << evaluateNewton(t_test) << " ед.\n\n\n\n";

    cout << "ЗАДАНИЕ 2: Метод бисекции (E(t) - 9 = 0)\n" << endl;

    //2.1
    double a = 1.0, b = 2.0;
    for (int iter = 1; iter <= 3; ++iter) {
        double c = (a + b) / 2.0;
        if (f(a, PDK) * f(c, PDK) <= 0) {
            b = c;
        }
        else {
            a = c;
        }
    }
    cout << "(3 итерации) Момент ПДК: " << (a + b) / 2.0
        << " ч, погрешность: " << (b - a) / 2.0 << endl;

    // 2.2.(до 0.000001)
    a = 1.0; b = 2.0;
    double eps = 1e-6;
    int total_iters = 0;
    while ((b - a) / 2.0 > eps) {
        double c = (a + b) / 2.0;
        if (f(a, PDK) * f(c, PDK) <= 0) {
            b = c;
        }
        else {
            a = c;
        }
        total_iters++;
    }
    cout << "(Точный расчёт за " << total_iters << " итер.) Момент ПДК: "
        << (a + b) / 2.0 << " ч, погрешность: " << (b - a) / 2.0 << "\n\n\n\n";

   
    cout << "ЗАДАНИЕ 3:Метод трапеций\n" << endl;
    int n1 = 3, n2 = 6;
    double I_3 = trapezoidal(0.0, 3.0, n1);
    double I_6 = trapezoidal(0.0, 3.0, n2);

    //правило Рунге
    double runge_err = fabs(I_6 - I_3) / 3.0;
    double I_refined = I_6 + (I_6 - I_3) / 3.0;

    cout << "Доза при n = " << n1 << ": " << I_3 << endl;
    cout << "Доза при n = " << n2 << ": " << I_6 << endl;
    cout << "Оценка погрешности по Рунге: " << runge_err << endl;
    cout << "Уточнённая доза загрязнения: " << I_refined << " ед." << endl;

    return 0;
}
