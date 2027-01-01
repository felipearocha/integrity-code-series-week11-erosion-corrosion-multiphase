"""
Physics-correction tests (Week 11 remediation audit).

These encode the CORRECT physics that the audit found wrong or unbounded:
  - DNV bend erosion must NOT carry an extra sin(alpha) (the angle dependence is
    F(alpha) plus the 1/sin(alpha) already inside A_t).
  - The elbow wall-loss field must be clamped to the pipe wall thickness (metal
    loss cannot exceed the wall).
  - Beggs-Brill transition holdup must use the A-weighted interpolation, not a
    flat 0.5 blend.
  - NORSOK Eq.22 friction uses the exponent as printed in the 2017 edition (0.33).
  - corrosion_rate must not silently extrapolate fCO2 outside NORSOK's window.
  - A proper API 579 Part-5 Level-1 RSF uses the Folias bulging factor Mt.

Written test-first: with the pre-remediation code these FAIL.
"""
import math

import pytest

from src import constants as C
from src import erosion_dnv as ero
from src import multiphase_flow as mpf
from src import hydrodynamics as hyd
from src import elbow_field as ef
from src import corrosion_norsok as cor
from src import ffs_api579 as ffs


def test_bend_erosion_has_no_extra_sin_alpha():
    # DNV-RP-O501 bend: E = K*m*U^n*F(alpha)/(rho_t*A_t)*C1*C_unit, A_t = pi*D^2/(4 sin a).
    # The only angle factors are F(alpha) and the 1/sin(alpha) inside A_t.
    m_dot, u_p, d, rod = 1.0e-4, 15.0, 0.1, 1.5
    alpha = math.radians(30.0)  # Eq.8.15 by hand at R/D=1.5
    a_t = math.pi * d ** 2 / (4.0 * math.sin(alpha))
    fa = ero.f_alpha(math.degrees(alpha))
    expected = (C.DNV_K_STEEL * m_dot * u_p ** C.DNV_N_STEEL * fa) / (C.RHO_STEEL * a_t) \
        * C.DNV_C1_BEND * C.DNV_C_UNIT
    got = ero.erosion_bend(m_dot, u_p, d, rod)
    assert abs(got - expected) / expected < 0.01, (
        f"bend erosion carries a spurious sin(alpha): got {got:.5g}, expected {expected:.5g}")


def test_wall_loss_field_is_clamped_to_wall_thickness():
    # Aggressive rates over a long interval must not report metal loss beyond the wall.
    angles, circ, loss = ef.wall_loss_field(
        s_mean=100.0, e0_bend=5.0, c0_protected=8.0, c0_bare=12.0, service_years=20.0,
        f_co2=1.0)
    peak, a_deg, c_deg = ef.peak_loss(angles, circ, loss)
    assert peak <= C.WALL_THICKNESS_MM + 1e-9, (
        f"wall loss {peak:.2f} mm exceeds the {C.WALL_THICKNESS_MM} mm wall")


def test_wall_loss_field_uses_norsok_shear_exponent():
    # No erosion and c0_bare == c0, so the field is pure c0 * (S_local/S_mean)^exp.
    # At fCO2 = 1 bar the NORSOK exponent is 0.146.
    s_mean = 20.0
    angles, circ, loss = ef.wall_loss_field(s_mean, 0.0, 1.0, 1.0, 1.0, f_co2=1.0)
    _, s_ext, _ = hyd.elbow_angular_shear_profile(s_mean, len(angles))
    assert loss[20][0] == pytest.approx((s_ext[20] / s_mean) ** 0.146)


def test_beggs_brill_transition_holdup_is_A_weighted():
    # transition E_L = A*E_seg + (1-A)*E_int, A=(L3-Fr)/(L3-L2); NOT a flat 0.5 blend.
    lam, fr = 0.36, 0.02
    regime = mpf.beggs_brill_regime(lam, fr)
    assert regime == "transition"
    l2 = 0.0009252 * lam ** (-2.4684)
    l3 = 0.10 * lam ** (-1.4516)
    a_w = (l3 - fr) / (l3 - l2)
    seg = mpf.beggs_brill_holdup(lam, fr, "segregated")
    inter = mpf.beggs_brill_holdup(lam, fr, "intermittent")
    expected = a_w * seg + (1.0 - a_w) * inter
    got = mpf.beggs_brill_holdup(lam, fr, "transition")
    assert abs(got - expected) < 1e-6, f"transition holdup not A-weighted: {got:.4f} vs {expected:.4f}"


def test_norsok_friction_uses_printed_exponent():
    # M-506:2017 Clause 8.4, Eq.22 prints the exponent as 0.33.
    s = hyd.norsok_wall_shear(1000.0, 3.0, 0.1, 1.0e-3)
    term = 20000.0 * C.PIPE_ROUGHNESS / 0.1 + 1.0e6 * 1.0e-3 / (1000.0 * 3.0 * 0.1)
    f = C.NORSOK_FRICTION_C * (1.0 + term ** 0.33)
    expected = 0.5 * 1000.0 * f * 3.0 ** 2
    assert abs(s - expected) / expected < 1e-6, f"friction exponent differs from Eq.22: {s:.4f} vs {expected:.4f}"


def test_corrosion_rate_guards_fco2_envelope():
    # fCO2 well outside NORSOK's [0.1, 10] window must not be silently extrapolated
    # to an absurd rate; expect either a clamp (bounded) or a raised flag.
    cr = cor.corrosion_rate(60.0, 500.0, 500.0, 19.0, 4.0)
    assert cr < 60.0, f"fCO2 far outside envelope silently extrapolated to {cr:.1f} mm/yr"


def test_folias_factor_uses_diameter_handcalc():
    # L=200, R=84 (D=168), t=12.7: lambda = 1.285*200/sqrt(168*12.7) = 5.5645,
    # Mt = sqrt(1 + 0.48*lambda^2) = 3.9824
    assert ffs.folias_factor(200.0, 84.0, 12.7) == pytest.approx(3.9824, abs=1e-3)


def test_api579_rsf_uses_folias_bulging_factor():
    # A long shallow LTA (large 2c) must have a LOWER RSF than a short one at the
    # same depth, because the Folias factor Mt grows with flaw length.
    rsf_short = ffs.rsf_part5(t_actual=8.0, t_nominal=12.7,
                              lta_length_mm=20.0, radius_mm=150.0)
    rsf_long = ffs.rsf_part5(t_actual=8.0, t_nominal=12.7,
                             lta_length_mm=400.0, radius_mm=150.0)
    assert 0.0 <= rsf_long < rsf_short <= 1.0, (
        f"Part-5 RSF must fall with flaw length via Mt: short={rsf_short:.3f} long={rsf_long:.3f}")


def test_corrosion_rate_holds_wall_shear_inside_table_3_range():
    # M-506:2017 Table 3: wall shear stress 1 to 150 Pa. Eq.1 at 60 C, fCO2 from
    # Eq.7, pH 4.0 (Table 2: 1.836 - 0.1818*4), shear held at 150 Pa.
    f = 10 ** (60.0 * (0.0031 - 1.4 / 333.15))
    expected = (10.695 * f ** 0.62 * (150.0 / 19.0) ** (0.146 + 0.0324 * math.log10(f))
                * (1.836 - 0.1818 * 4.0))
    assert cor.corrosion_rate(60.0, 1.0, 60.0, 900.0, 4.0) == pytest.approx(expected)
    assert cor.corrosion_rate(60.0, 1.0, 60.0, 0.2, 4.0) == pytest.approx(
        cor.corrosion_rate(60.0, 1.0, 60.0, 1.0, 4.0))


def test_wall_loss_field_does_not_extrapolate_local_shear():
    # Mean shear at the 150 Pa limit: local peaks above it must not raise the rate.
    _, _, loss = ef.wall_loss_field(150.0, 0.0, 1.0, 1.0, 1.0, f_co2=1.0)
    assert max(max(row) for row in loss) == pytest.approx(1.0)


def test_reference_wall_is_nps6_sch80():
    # ASME B36.10M: NPS 6 Sch 80 wall = 10.97 mm (the reference elbow is 6 in).
    from src import ec_model as ecm
    assert C.WALL_THICKNESS_MM == 10.97
    assert ecm.Operating(0.01, 0.1, 0.1524, 60, 60, 1.0, 5.5).t_nominal_mm == 10.97


def test_kim2021_table2_as_printed():
    # Kim et al. 2021 NET 53:3003, Table 2 (p. 3005), columns 2/4/7/10/12 m/s.
    assert C.KIM2021_FAC_PIPE == {7: 0.54, 10: 0.80, 12: 0.99}
    assert C.KIM2021_FAC_CYLINDER == {2: 0.83, 4: 1.38, 10: 9.1}
