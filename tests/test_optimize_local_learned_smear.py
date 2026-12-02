"""CPU mechanism checks for the local positive Bernstein smear candidate."""
import numpy as np
import pytest

from tasks.optimize_gaussian.features import plaquettes
from tasks.optimize_gaussian.kernels import apply_kernel
from tasks.optimize_gaussian.local_learned_smear import (
    bernstein_blocks_dense,
    gaussian_two_step_sandwich,
    local_bernstein_smear,
    local_control_fields,
)


def _random_su3(rng):
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    q[:, -1] *= np.exp(-1j * np.angle(np.linalg.det(q)))
    return q


def _random_links(seed=4, shape=(2, 2, 2)):
    rng = np.random.default_rng(seed)
    return np.asarray([
        np.asarray([_random_su3(rng) for _ in range(np.prod(shape))]).reshape(*shape, 3, 3)
        for _ in range(3)
    ])


def _dense_y(links):
    z, y, x = links.shape[1:4]
    size = z * y * x * 3
    basis = np.eye(size, dtype=np.complex128).reshape(z, y, x, 3, size)
    coeffs = np.ones((3, z, y, x), dtype=np.float64)
    kernel = apply_kernel(basis, links, coeffs).reshape(size, size)
    identity = np.eye(size)
    return (identity + (kernel - identity) / 6.0) / 2.0


def _gauge_transform(links, seed=9):
    rng = np.random.default_rng(seed)
    g = np.asarray([
        _random_su3(rng) for _ in range(np.prod(links.shape[1:4]))
    ]).reshape(*links.shape[1:4], 3, 3)
    changed = []
    for direction in range(3):
        g_plus = np.roll(g, -1, axis=2 - direction)
        changed.append(g @ links[direction] @ g_plus.conj().swapaxes(-1, -2))
    return np.asarray(changed), g


def _site_color_gauge_matrix(g):
    size = int(np.prod(g.shape[:3])) * 3
    out = np.zeros((size, size), dtype=np.complex128)
    for site, matrix in enumerate(g.reshape(-1, 3, 3)):
        sl = slice(3 * site, 3 * site + 3)
        out[sl, sl] = matrix
    return out


def test_bernstein_blocks_are_positive_and_sum_to_identity():
    rng = np.random.default_rng(15)
    q, _ = np.linalg.qr(rng.normal(size=(9, 9)))
    spectrum = np.linspace(0.0, 1.0, 9)
    y = q @ np.diag(spectrum) @ q.T
    blocks, roots = bernstein_blocks_dense(y)
    np.testing.assert_allclose(sum(blocks), np.eye(9), rtol=0.0, atol=2e-14)
    for block, root in zip(blocks, roots):
        assert np.linalg.eigvalsh(block)[0] >= -2e-14
        np.testing.assert_allclose(root @ root, block, rtol=0.0, atol=2e-14)


def test_constant_local_controls_reproduce_fixed_bernstein_filter():
    rng = np.random.default_rng(19)
    q, _ = np.linalg.qr(rng.normal(size=(6, 6)))
    y = q @ np.diag([0.0, 0.17, 0.36, 0.61, 0.83, 1.0]) @ q.T
    controls = np.array([0.03, 0.2, 0.47, 0.8, 1.0])
    site = np.repeat(controls[:, None], 2, axis=1).reshape(5, 1, 1, 2)
    actual = local_bernstein_smear(y, site, ncolor=3)
    blocks, _ = bernstein_blocks_dense(y)
    expected = sum(controls[i] * blocks[i] for i in range(5))
    np.testing.assert_allclose(actual, expected, rtol=0.0, atol=2e-14)


def test_local_coefficients_form_a_positive_contraction_and_bounded_sandwich():
    links = _random_links()
    controls = local_control_fields(
        links, np.array([[-0.7, 1.2], [0.1, -0.9], [-1.0, 0.5], [0.3, 0.2]])
    )
    y = _dense_y(links)
    p = local_bernstein_smear(y, controls)
    p_eigenvalues = np.linalg.eigvalsh(p)
    assert p_eigenvalues[0] >= -2e-11
    assert p_eigenvalues[-1] <= 1.0 + 2e-11
    sandwich = gaussian_two_step_sandwich(y, p)
    s_eigenvalues = np.linalg.eigvalsh(sandwich)
    assert s_eigenvalues[0] >= -2e-10
    assert s_eigenvalues[-1] <= 1.6**4 + 2e-9


def test_local_plaquette_controls_and_operator_are_gauge_covariant():
    links = _random_links(seed=10)
    changed, g = _gauge_transform(links)
    np.testing.assert_allclose(plaquettes(links), plaquettes(changed), rtol=0.0, atol=2e-13)
    theta = np.array([[-0.8, 0.7], [0.4, -1.1], [0.1, 0.2], [-0.2, 0.9]])
    controls = local_control_fields(links, theta)
    changed_controls = local_control_fields(changed, theta)
    np.testing.assert_allclose(controls, changed_controls, rtol=0.0, atol=2e-13)
    y = _dense_y(links)
    changed_y = _dense_y(changed)
    gauge = _site_color_gauge_matrix(g)
    np.testing.assert_allclose(changed_y, gauge @ y @ gauge.conj().T, rtol=0.0, atol=3e-13)
    p = local_bernstein_smear(y, controls)
    changed_p = local_bernstein_smear(changed_y, changed_controls)
    np.testing.assert_allclose(changed_p, gauge @ p @ gauge.conj().T, rtol=0.0, atol=2e-12)


def test_d4_one_preserves_an_existing_y_equals_one_mode():
    # One site, three colors; every vector is in the Y=I endpoint subspace.
    y = np.eye(3)
    controls = np.asarray([[[[0.2]]], [[[0.5]]], [[[0.1]]], [[[0.9]]], [[[1.0]]]])
    p = local_bernstein_smear(y, controls)
    np.testing.assert_allclose(p, np.eye(3), rtol=0.0, atol=1e-14)


@pytest.mark.parametrize("controls", [
    np.array([[[[0.0]]], [[[0.0]]], [[[0.0]]], [[[0.0]]], [[[0.99]]]]),
    np.array([[[[-0.1]]], [[[0.0]]], [[[0.0]]], [[[0.0]]], [[[1.0]]]]),
])
def test_invalid_local_controls_are_rejected(controls):
    with pytest.raises(ValueError):
        local_bernstein_smear(np.eye(3), controls)


def test_local_control_coefficients_require_finite_bounded_real_values():
    links = _random_links()
    with pytest.raises(ValueError, match=r"shape \(4,2\)"):
        local_control_fields(links, np.zeros((3, 2)))
    with pytest.raises(ValueError, match=r"\[-32,32\]"):
        local_control_fields(links, np.full((4, 2), 33.0))
    with pytest.raises(ValueError, match="real integer or floating"):
        local_control_fields(links, np.full((4, 2), 1.0 + 2.0j))


def test_unsandwiched_anticommutator_negative_control_is_not_positive():
    d = np.diag([1.0, 0.0])
    b = 0.5 * np.asarray([[1.0, 1.0], [1.0, 1.0]])
    wrong = 0.5 * (d @ b + b @ d)
    assert np.linalg.det(wrong) < 0.0
    assert np.linalg.eigvalsh(wrong)[0] < 0.0
