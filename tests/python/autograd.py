"""Optional first-order pullbacks checked against a complex-frequency divider."""
import argparse
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "python"), str(ROOT / "examples/python")]
from mirch import Differentiable
from differentiable import filter_design

SCALE = np.array([1000., 1e-9, 1000.])
POINTS = np.array([[1., 3., 2.], [3., 1., 2.], [2., .1, 10.]])
WEIGHT = np.array([.75, -.025])


def reference(x):
    # The 1 V input sees Rin in series with Rload parallel to Cload.
    r, c, load = x
    z = 1 + r/load + 1j*r*c/1.2
    dlog = np.array([1/load + 1j*c/1.2, 1j*r/1.2, -r/load**2]) / z
    y = np.array([1/abs(z), -math.degrees(math.atan2(z.imag, z.real))])
    jac = np.stack([-y[0]*dlog.real, -np.degrees(dlog.imag)])
    return y, jac


def check_torch(sim):
    import torch

    points = torch.tensor(POINTS, requires_grad=True)
    scale = torch.tensor(SCALE)
    # Ask for every point before differentiating. The backward pass must
    # pull back through its own Jacobian, even after the next edit.
    values = torch.stack([sim.torch(x * scale) for x in points])
    (values @ torch.tensor(WEIGHT)).sum().backward()
    for y, grad, x in zip(values.detach().numpy(), points.grad.numpy(), POINTS, strict=True):
        expected, jac = reference(x)
        np.testing.assert_allclose(y, expected, rtol=1e-11)
        np.testing.assert_allclose(grad, WEIGHT @ jac, rtol=1e-11)
    with np.testing.assert_raises(ValueError):
        sim.torch(points[0].float())
    with np.testing.assert_raises_regex(RuntimeError, "first-order"):
        torch.autograd.functional.hessian(lambda x: sim.torch(x * scale)[0], points[0])
    physical = points[0] * scale
    y = sim.torch(physical)
    with torch.no_grad():
        physical.mul_(2)
    with np.testing.assert_raises_regex(RuntimeError, "inplace"):
        y[0].backward()


def check_jax(sim):
    import jax
    import jax.numpy as jnp

    jax.config.update("jax_enable_x64", True)

    def outputs(x):
        return sim.jax(x * SCALE)

    gradients = jax.jit(jax.vmap(jax.value_and_grad(lambda x: outputs(x) @ WEIGHT)))
    values, grads = gradients(jnp.array(POINTS))
    for value, grad, x in zip(values, grads, POINTS, strict=True):
        y, jac = reference(x)
        np.testing.assert_allclose(value, y @ WEIGHT, rtol=1e-11)
        np.testing.assert_allclose(grad, WEIGHT @ jac, rtol=1e-11)
    with np.testing.assert_raises(ValueError):
        sim.jax(jnp.array(POINTS[0], dtype=jnp.float32))
    # A zero Hessian for this filter would be a plausible wrong answer.
    with np.testing.assert_raises((ValueError, NotImplementedError)):
        jax.jacrev(jax.jacrev(outputs))(jnp.array(POINTS[0]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["torch", "jax"])
    backend = parser.add_mutually_exclusive_group()
    backend.add_argument("--mirch")
    backend.add_argument("--library")
    args = parser.parse_args()
    options = {"backend": "native", "library": args.library} if args.library else {"mirch": args.mirch}
    with Differentiable(filter_design(), ["Rin.r", "Cload.c", "Rload.r"],
                        {"amplitude": "V", "phase": "deg"}, **options) as session:
        (check_jax if args.mode == "jax" else check_torch)(session)
