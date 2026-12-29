"""Fit a loaded RC filter with SciPy or differentiate its mismatch with JAX or PyTorch."""
import argparse
from math import pi, sqrt

from mirch import Circuit, Differentiable


def filter_design():
    return (Circuit().voltage("Vin", "src", 0, ac=1)
            .resistor("Rin", "src", "out", 1000)
            .resistor("Rload", "out", 0, 2000)
            .capacitor("Cload", "out", 0, "3n")
            .ac(1 / (2*pi*1.2e-6))
            .measure("amplitude", "v(out) mag")
            .measure("phase", "v(out) phase"))


# Fit the measured amplitude and phase at a single frequency. The host
# uses kOhm and nF to keep the two design coordinates on similar scales.
SI = (1e3, 1e-9)
START = (1., 3.)
TARGET = (.4/sqrt(2), -45.)
SCALE = (.4, 45.)


def scipy_fit(sim):
    import numpy as np
    from scipy.optimize import minimize

    def loss(x):
        values, jacobian = sim(x * SI)
        residual = (np.array(values) - TARGET) / SCALE
        return .5 * residual @ residual, ((residual / SCALE) @ jacobian) * SI

    fit = minimize(loss, START, jac=True, bounds=[(.1, 10.)]*2, method="L-BFGS-B",
                   options={"gtol": 1e-10, "ftol": 1e-14})
    if not fit.success:
        raise RuntimeError(fit.message)
    np.testing.assert_allclose(fit.x, [3., 1.], rtol=1e-6)
    print(f"{fit.x[0]:.7g} kOhm, {fit.x[1]:.7g} nF after {fit.nfev} evaluations")


def torch_gradient(sim):
    import torch

    x = torch.tensor(START, dtype=torch.float64, requires_grad=True)
    y = sim.torch(x * x.new_tensor(SI))
    residual = (y - x.new_tensor(TARGET)) / x.new_tensor(SCALE)
    loss = .5 * residual @ residual
    loss.backward()
    return loss.detach().item(), x.grad.tolist()


def jax_gradient(sim):
    import jax
    import jax.numpy as jnp

    def loss(x):
        y = sim.jax(x * jnp.array(SI))
        residual = (y - jnp.array(TARGET)) / jnp.array(SCALE)
        return .5 * residual @ residual

    value, gradient = jax.jit(jax.value_and_grad(loss))(jnp.array(START))
    return float(value), gradient.tolist()


def session(library=None, mirch=None):
    options = {"backend": "native", "library": library} if library else {"mirch": mirch}
    return Differentiable(filter_design(), ["Rin.r", "Cload.c"],
                          {"amplitude": "V", "phase": "deg"}, **options)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["scipy", "torch", "jax"])
    backend = parser.add_mutually_exclusive_group()
    backend.add_argument("--mirch")
    backend.add_argument("--library")
    args = parser.parse_args()
    with session(args.library, args.mirch) as sim:
        if args.mode == "scipy":
            scipy_fit(sim)
        else:
            if args.mode == "jax":
                import jax
                jax.config.update("jax_enable_x64", True)
                value, gradient = jax_gradient(sim)
            else:
                value, gradient = torch_gradient(sim)
            print(f"loss {value:.9g}, dL/d(kOhm) {gradient[0]:.9g}, dL/d(nF) {gradient[1]:.9g}")
