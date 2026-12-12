import sympy as sp
import time
import numpy as np

print("Завдання 2: Аналітичний метод")

x = sp.Symbol('x', real=True)

f_inner = 3*x**2 + 5*x - 4
G_sym = sp.Abs(f_inner) + 3

der_1 = sp.diff(f_inner, x)
un = sp.solve(der_1, x)

top = sp.solve(f_inner, x)

abc = un + top

valid_points = [float(p.evalf()) for p in abc if 0 <= p.evalf() <= 1]

print(f"Функція: G(x) = |{f_inner}| + 3")
print(f"Знайдені критичні точки на інтервалі [0, 1]: {valid_points}")

if valid_points:
    x_min_analytical = valid_points[0]
    G_min_analytical = abs(3*x_min_analytical**2 + 5*x_min_analytical - 4) + 3
    print(f"Аналітичний мінімум: x = {x_min_analytical:.5f}, G(x) = {G_min_analytical:.5f}\n")


print("Завдання 4: Брутфорс")

counter_TF = 0

def G(x_val):
    global counter_TF
    counter_TF += 1
    return abs(3*x_val**2 + 5*x_val - 4) + 3

a, b = 0, 1
eps = 0.001

start_time = time.perf_counter()

x_best = a
G_best = G(a)

current_x = a + eps
while current_x <= b + (eps / 10):
    current_G = G(current_x)
    if current_G < G_best:
        G_best = current_G
        x_best = current_x
    current_x += eps

end_time = time.perf_counter()
execution_time = end_time - start_time

print(f"Знайдений мінімум: x = {x_best:.5f}")
print(f"Значення функції G(x) = {G_best:.5f}")
print(f"Кількість обчислень функції (КОЦФ): {counter_TF}")
print(f"Час виконання: {execution_time:.6f} секунд\n")

print("Завдання 5: ДСК")

def dsk_method(start_x, h):
    evals_count = 0

    def calc_g(x_val):
        nonlocal evals_count
        evals_count += 1
        return abs(3 * x_val ** 2 + 5 * x_val - 4) + 3

    f0 = calc_g(start_x)
    f_plus = calc_g(start_x + h)
    f_minus = calc_g(start_x - h)

    if f_minus >= f0 >= f_plus:
        step = h
        x_prev = start_x
        x_curr = start_x + h
        f_curr = f_plus
    elif f_minus <= f0 <= f_plus:
        step = -h
        x_prev = start_x
        x_curr = start_x - h
        f_curr = f_minus
    elif f_minus >= f0 <= f_plus:
        return sorted([start_x - abs(h), start_x + abs(h)]), evals_count
    else:
        return sorted([start_x - h, start_x + h]), evals_count

    while True:
        step *= 2
        x_next = x_curr + step
        f_next = calc_g(x_next)

        if f_next < f_curr:
            x_prev = x_curr
            x_curr = x_next
            f_curr = f_next
        else:
            return sorted([x_prev, x_next]), evals_count


start_point = 0.0

h_values_list = [0.001, 0.01, 0.1, 1.0]

for current_h in h_values_list:
    start_time_dsk = time.perf_counter()
    interval, total_evals = dsk_method(start_point, current_h)
    end_time_dsk = time.perf_counter()
    dsk_execution_time = end_time_dsk - start_time_dsk

    print(f"Початковий крок h = {current_h}:")
    print(f"  Новий інтервал невизначеності: [{interval[0]:.5f}, {interval[1]:.5f}]")
    print(f"  КОЦФ: {total_evals}")
    print(f"  Час виконання: {dsk_execution_time:.6f} секунд\n")


def dichotomy_method(a, b, eps):
    evals_count = 0
    delta = eps / 2.1

    def calc_g(x_val):
        nonlocal evals_count
        evals_count += 1
        return abs(3 * x_val ** 2 + 5 * x_val - 4) + 3

    start_time = time.perf_counter()
    while (b - a) > eps:
        x1 = (a + b) / 2 - delta
        x2 = (a + b) / 2 + delta
        if calc_g(x1) < calc_g(x2):
            b = x2
        else:
            a = x1

    end_time = time.perf_counter()
    return (a + b) / 2, evals_count, end_time - start_time


def golden_section_method(a, b, eps):
    evals_count = 0
    phi = (1 + 5 ** 0.5) / 2
    resphi = 2 - phi

    def calc_g(x_val):
        nonlocal evals_count
        evals_count += 1
        return abs(3 * x_val ** 2 + 5 * x_val - 4) + 3

    start_time = time.perf_counter()

    x1 = a + resphi * (b - a)
    x2 = b - resphi * (b - a)
    f1 = calc_g(x1)
    f2 = calc_g(x2)

    while (b - a) > eps:
        if f1 < f2:
            b = x2
            x2 = x1
            f2 = f1
            x1 = a + resphi * (b - a)
            f1 = calc_g(x1)
        else:
            a = x1
            x1 = x2
            f1 = f2
            x2 = b - resphi * (b - a)
            f2 = calc_g(x2)

    end_time = time.perf_counter()
    return (a + b) / 2, evals_count, end_time - start_time


eps_val = 0.001
res_d, ev_d, t_d = dichotomy_method(0, 1, eps_val)
res_g, ev_g, t_g = golden_section_method(0, 1, eps_val)

print("Завдання 6: Результати для [0, 1]")
print(f"Дихотомія: x={res_d:.5f}, КОЦФ={ev_d}, Час={t_d:.6f}")
print(f"Золотий перетин: x={res_g:.5f}, КОЦФ={ev_g}, Час={t_g:.6f}")