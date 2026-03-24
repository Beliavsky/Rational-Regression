"""
compare a rational (3,2) fit, a cubic polynomial fit, and a cubic smoothing
spline fit for noisy data

    y = f(x) + noise

default example:
    f(x) = sin(k*x)

true function:
    edit true_func() and true_params

rational model:
    r(z) = (a0 + a1*z + a2*z**2 + a3*z**3) / (1 + b1*z + b2*z**2)

polynomial model:
    p(z) = c0 + c1*z + c2*z**2 + c3*z**3

spline model:
    cubic smoothing spline fit to (x, y)

where z is x scaled to [-1, 1] for numerical stability.
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import least_squares
from scipy.interpolate import UnivariateSpline


# -----------------------------
# user settings
# -----------------------------
seed = 123
n = 300
x_min = -4.0
x_max = 4.0
noise_sd = 0.15

true_params = {
    "name": "sin",
    "k": 1.0,
}

# initial guess for rational parameters:
# [a0, a1, a2, a3, b1, b2]
theta0 = np.array([0.0, 1.0, 0.0, 0.0, 0.0, 0.0], dtype=float)

# penalty to discourage poles inside the fitted x-range
den_floor = 0.15
penalty_weight = 10.0

# spline settings
# if None, use a default smoothing level near n * noise_sd**2
spline_s = None
spline_k = 3


# -----------------------------
# true function
# -----------------------------
def true_func(x, p):
    """
    return the true noiseless function

    change this function easily
    """
    name = p.get("name", "sin")

    if name == "sin":
        k = p.get("k", 2.0)
        return np.sin(k * x)

    elif name == "cos":
        k = p.get("k", 2.0)
        return np.cos(k * x)

    elif name == "sinc":
        k = p.get("k", 2.0)
        u = k * x
        out = np.ones_like(u)
        mask = np.abs(u) > 1.0e-12
        out[mask] = np.sin(u[mask]) / u[mask]
        return out

    elif name == "exp_decay_sin":
        k = p.get("k", 2.0)
        lam = p.get("lam", 0.4)
        return np.exp(-lam * np.abs(x)) * np.sin(k * x)

    elif name == "linear_plus_sin":
        k = p.get("k", 2.0)
        c = p.get("c", 0.25)
        return c * x + np.sin(k * x)

    elif name == "logistic":
        a = p.get("a", 1.0)
        b = p.get("b", 0.0)
        return 1.0 / (1.0 + np.exp(-a * (x - b)))

    else:
        raise ValueError(f"unknown true function name: {name}")


# -----------------------------
# utilities
# -----------------------------
def scale_x(x, x_lo, x_hi):
    """
    affine map from [x_lo, x_hi] to [-1, 1]
    """
    return 2.0 * (x - x_lo) / (x_hi - x_lo) - 1.0


def rmse(yhat, y):
    return np.sqrt(np.mean((yhat - y) ** 2))


# -----------------------------
# rational model
# -----------------------------
def rational32(z, theta):
    a0, a1, a2, a3, b1, b2 = theta
    num = a0 + a1 * z + a2 * z**2 + a3 * z**3
    den = 1.0 + b1 * z + b2 * z**2
    return num / den


def rational_residuals(theta, z, y, den_floor=0.15, penalty_weight=10.0):
    a0, a1, a2, a3, b1, b2 = theta

    num = a0 + a1 * z + a2 * z**2 + a3 * z**3
    den = 1.0 + b1 * z + b2 * z**2

    fit_resid = y - num / den

    # soft penalty when denominator gets too close to zero
    margin = np.maximum(0.0, den_floor - np.abs(den))
    pole_penalty = penalty_weight * margin

    return np.concatenate([fit_resid, pole_penalty])


def fit_rational32(x, y, theta0, den_floor=0.15, penalty_weight=10.0):
    z = scale_x(x, x.min(), x.max())
    res = least_squares(
        rational_residuals,
        x0=theta0,
        args=(z, y, den_floor, penalty_weight),
        method="trf",
    )
    return res


# -----------------------------
# polynomial model
# -----------------------------
def cubic_poly(z, coef):
    """
    coef = [c0, c1, c2, c3]
    """
    c0, c1, c2, c3 = coef
    return c0 + c1 * z + c2 * z**2 + c3 * z**3


def fit_cubic_poly(x, y):
    z = scale_x(x, x.min(), x.max())

    # np.polyfit returns highest power first
    p = np.polyfit(z, y, deg=3)
    c3, c2, c1, c0 = p
    coef = np.array([c0, c1, c2, c3], dtype=float)

    return coef


# -----------------------------
# spline model
# -----------------------------
def fit_smoothing_spline(x, y, noise_sd=None, s=None, k=3):
    """
    fit a cubic smoothing spline

    if s is None and noise_sd is given, use the rough heuristic
        s = n * noise_sd**2

    smaller s -> wigglier fit
    s = 0     -> interpolation
    """
    if s is None:
        if noise_sd is None:
            s = len(x)
        else:
            s = len(x) * noise_sd**2

    spline = UnivariateSpline(x, y, s=s, k=k)
    return spline, s


# -----------------------------
# data simulation
# -----------------------------
def simulate_data(n, x_min, x_max, noise_sd, true_params, seed=123):
    rng = np.random.default_rng(seed)
    x = np.linspace(x_min, x_max, n)
    y_true = true_func(x, true_params)
    y = y_true + rng.normal(0.0, noise_sd, size=n)
    return x, y_true, y


# -----------------------------
# main
# -----------------------------
def main():
    x, y_true, y = simulate_data(
        n=n,
        x_min=x_min,
        x_max=x_max,
        noise_sd=noise_sd,
        true_params=true_params,
        seed=seed,
    )

    z = scale_x(x, x.min(), x.max())

    # rational fit
    rat_res = fit_rational32(
        x=x,
        y=y,
        theta0=theta0,
        den_floor=den_floor,
        penalty_weight=penalty_weight,
    )
    y_rat = rational32(z, rat_res.x)

    # cubic polynomial fit
    poly_coef = fit_cubic_poly(x, y)
    y_poly = cubic_poly(z, poly_coef)

    # cubic smoothing spline fit
    spline, spline_s_used = fit_smoothing_spline(
        x=x,
        y=y,
        noise_sd=noise_sd,
        s=spline_s,
        k=spline_k,
    )
    y_spline = spline(x)

    # diagnostics
    print("true function parameters:")
    print(true_params)
    print()

    print("rational (3,2) fit:")
    print("  success:", rat_res.success)
    print("  message:", rat_res.message)
    print("  parameters [a0, a1, a2, a3, b1, b2]:")
    print(" ", rat_res.x)
    print("  rmse vs true:", rmse(y_rat, y_true))
    print("  rmse vs noisy data:", rmse(y_rat, y))
    print()

    print("cubic polynomial fit:")
    print("  parameters [c0, c1, c2, c3]:")
    print(" ", poly_coef)
    print("  rmse vs true:", rmse(y_poly, y_true))
    print("  rmse vs noisy data:", rmse(y_poly, y))
    print()

    print("cubic smoothing spline fit:")
    print("  spline degree k:", spline_k)
    print("  smoothing s:", spline_s_used)
    print("  rmse vs true:", rmse(y_spline, y_true))
    print("  rmse vs noisy data:", rmse(y_spline, y))
    print()

    # check denominator behavior on fitted points
    a0, a1, a2, a3, b1, b2 = rat_res.x
    den = 1.0 + b1 * z + b2 * z**2
    print("rational denominator on fitted grid:")
    print("  min(den):", den.min())
    print("  max(den):", den.max())
    print("  min(abs(den)):", np.min(np.abs(den)))

    # plot
    plt.figure(figsize=(10, 6))
    plt.scatter(x, y, s=15, alpha=0.45, label="noisy data")
    plt.plot(x, y_true, linewidth=2.0, label="true function")
    plt.plot(x, y_rat, linewidth=2.0, label="rational fit (3,2)")
    plt.plot(x, y_poly, linewidth=2.0, label="cubic polynomial fit")
    plt.plot(x, y_spline, linewidth=2.0, label="cubic smoothing spline")
    plt.xlabel("x")
    plt.ylabel("y")
    plt.title("rational vs cubic polynomial vs smoothing spline")
    plt.legend()
    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
