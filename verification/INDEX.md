# Index of finite calculations

[Reproduction guide](README.md) · [Appendix A](../volumes/Heisenberg_01.pdf#page=257) · [Manifest](manifest.json)

The address opens the first page of the indicated section in the corresponding volume. A section may depend on other calculations. The entries describe the scope of the individual programs. Durations are approximate elapsed seconds for the recorded runs, including compilation where applicable.

## Exact calculations and enclosures

The final column links to the reference output. E denotes an exact calculation and I denotes an enclosure. A rational computation may be used to obtain an enclosure.

| Location | Test | Program | Scope | Seconds | Output |
|---|---|---|---|---:|---|
| [A014](../volumes/Heisenberg_14.pdf#page=84), Theorem 5.1 | E | [verify_berry.py](checks/thermal/verify_berry.py) | Check the two polynomial bounds for the Berry response | &lt;0.1 | [View](expected/verify_berry.py.txt) |
| [A067](../volumes/Heisenberg_14.pdf#page=40), Lemma 3.1 | E | [gaussian_hs_verify.py](checks/thermal/gaussian_hs_verify.py) | Certify the exponential polynomial bounds for the free radial Pauli Hessian | 1.0 | [View](expected/gaussian_hs_verify.py.txt) |
| [A086](../volumes/Heisenberg_06.pdf#page=238), Section 6 | I | [verify_loop_ten.cpp](checks/thermal/verify_loop_ten.cpp) | Verify the quadratic loop bound on the 2,145-point loop grid | 55.0 | [View](expected/verify_loop_ten.cpp.txt) |
| [A145](../volumes/Heisenberg_12.pdf#page=90), Section 5 | E | [verify_radial_mixtures.py](checks/thermal/verify_radial_mixtures.py) | Count the 21 real roots and bound the heat sum and its tail | 0.6 | [View](expected/verify_radial_mixtures.py.txt) |
| [A147](../volumes/Heisenberg_15.pdf#page=123), Lemma 4.2 | I | [verify_radial_projection.py](checks/thermal/verify_radial_projection.py) | Bound the trace multiplier on 80 rational cells and both tails | 0.2 | [View](expected/verify_radial_projection.py.txt) |
| [A150](../volumes/Heisenberg_06.pdf#page=252), Lemma 3.1 | E | [audit_radial_support.py](checks/thermal/audit_radial_support.py) | Check the radial identity, coefficient maps and subdivision counts | 6.5 | [View](expected/audit_radial_support.py.txt) |
| [A150](../volumes/Heisenberg_06.pdf#page=252), Lemma 3.1 and Section 5 | E | [verify_A150.py](checks/independent/verify_A150.py) | Independent polynomial identification and direct Bernstein checks on the 100 leaves | 0.2 | [View](expected/verify_A150.py.txt) |
| [A150](../volumes/Heisenberg_06.pdf#page=252), Section 5 | E | [verify_radial_support.py](checks/thermal/verify_radial_support.py) | Certify positivity on the three boxes by integer Bernstein subdivision | 1.0 | [View](expected/verify_radial_support.py.txt) |
| [A170](../volumes/Heisenberg_12.pdf#page=58), Section 6 | I | [verify_signed_loop.py](checks/thermal/verify_signed_loop.py) | Enclose all 1,540 signed loop grid points with integer arithmetic | 25.5 | [View](expected/verify_signed_loop.py.txt) |
| [A185](../volumes/Heisenberg_12.pdf#page=113), Section 9 | E | [static_certificate.py](checks/thermal/static_certificate.py) | Verify the conditional static transfer margins and alternate cutoff | 4.6 | [View](expected/static_certificate.py.txt) |
| [A185](../volumes/Heisenberg_12.pdf#page=113), Sections 5–7 | E | [static_tilted_verify.py](checks/thermal/static_tilted_verify.py) | Certify tilted static transfer, the heat supersolution and the two margins | 7.2 | [View](expected/static_tilted_verify.py.txt) |
| [Chapter 8](../volumes/Heisenberg_01.pdf#page=98), Lemma 8.7.1 | I | [verify_endpoint.py](checks/independent/verify_endpoint.py) | Independent rational recomputation of the six endpoint inequalities | 3.9 | [View](expected/verify_endpoint.py.txt) |
| [Chapter 8](../volumes/Heisenberg_01.pdf#page=98), Lemma 8.7.1 | I | [verify_scalar_endpoint.py](checks/pressure/verify_scalar_endpoint.py) | Endpoint estimate | 2.4 | [View](expected/verify_scalar_endpoint.py.txt) |
| [Chapter 10](../volumes/Heisenberg_01.pdf#page=120) | E | [check_minimax.py](checks/polynomial/check_minimax.py) | Integer word and conditional spectral moment table | &lt;0.1 | [View](expected/check_minimax.py.txt) |
| [Chapter 17](../volumes/Heisenberg_01.pdf#page=177) | E | [check_equal_pairs.py](checks/polynomial/check_equal_pairs.py) | Pair-law equality and positive triangle crossing probability | &lt;0.1 | [View](expected/check_equal_pairs.py.txt) |
| [N018](../volumes/Heisenberg_16.pdf#page=35) | E | [check_positive.py](checks/diagrams/check_positive.py) | Finite Hausdorff differences of diagram coefficients | &lt;0.1 | [View](expected/check_positive.py.txt) |
| [N018](../volumes/Heisenberg_16.pdf#page=35) | E | [check_wick.py](checks/diagrams/check_wick.py) | Pauli contractions against exchange-matrix derivatives | 0.9 | [View](expected/check_wick.py.txt) |
| [N018](../volumes/Heisenberg_16.pdf#page=35) | E | [connected_wick.py](checks/diagrams/connected_wick.py) `--order 7` | Connected multigraph enumeration and replica derivatives | 74.1 | [View](expected/connected_wick.py.txt) |
| [N019](../volumes/Heisenberg_16.pdf#page=10) | E | [check_pencil.py](checks/diagrams/check_pencil.py) | Reflected matrix pencil at two and three sites | 2.4 | [View](expected/check_pencil.py.txt) |
| [O004](../volumes/Heisenberg_03.pdf#page=130) | E | [verify_rotation.py](checks/contact/verify_rotation.py) | Rotation test and Bernstein coefficients through 5.18 | &lt;0.1 | [View](expected/verify_rotation.py.txt) |
| [O020](../volumes/Heisenberg_03.pdf#page=120), [O042](../volumes/Heisenberg_03.pdf#page=147), [O075](../volumes/Heisenberg_02.pdf#page=227) | E | [verify_estimates.py](checks/contact/verify_estimates.py) | Contact polynomial, spectral sums and four-mark normalization | 0.1 | [View](expected/verify_estimates.py.txt) |
| [O075](../volumes/Heisenberg_02.pdf#page=227), Section 4 | I | [f4cert.cpp](checks/contact/f4cert.cpp) | Integer rectangle sum for the four-mark bound | 54.7 | [View](expected/f4cert.cpp.txt) |
| [O075](../volumes/Heisenberg_02.pdf#page=227), Section 4 | I | [verify_rk2.cpp](checks/pressure/verify_rk2.cpp) | Four-mark estimate for reality through β = 8.60 | 52.6 | [View](expected/verify_rk2.cpp.txt) |
| [O075](../volumes/Heisenberg_02.pdf#page=227), Section 5 | I | [verify_rk.py](checks/pressure/verify_rk.py) | Strip inequality on the 512 × 512 grid | 6.1 | [View](expected/verify_rk.py.txt) |
| [O091](../volumes/Heisenberg_03.pdf#page=186) | E | [verify_singlet.py](checks/states/verify_singlet.py) | Anisotropic static-field trial on a rational grid | 1.3 | [View](expected/verify_singlet.py.txt) |
| [O110](../volumes/Heisenberg_03.pdf#page=181) | E | [verify_upper.py](checks/states/verify_upper.py) | Isotropic static-field trial and susceptibility penalty | 0.7 | [View](expected/verify_upper.py.txt) |
| [O114](../volumes/Heisenberg_04.pdf#page=202) | E | [check_walks.py](checks/contact/check_walks.py) | Integer Pauli moments and signed walks on two to five spins | 0.7 | [View](expected/check_walks.py.txt) |
| [O115](../volumes/Heisenberg_05.pdf#page=163) | I | [verify_zero_spin.py](checks/states/verify_zero_spin.py) | Gaussian log-cosh midpoint sum by interval arithmetic | 0.2 | [View](expected/verify_zero_spin.py.txt) |
| [P003](../volumes/Heisenberg_08.pdf#page=118), Section 2 | I | [verify_angular_interval.py](checks/pressure/verify_angular_interval.py) | Curvature in traceless directions | 1.0 | [View](expected/verify_angular_interval.py.txt) |
| [P004](../volumes/Heisenberg_08.pdf#page=133), Section 2 | E | [verify_angular_projection_gain.py](checks/pressure/verify_angular_projection_gain.py) | Angular projection | 2.1 | [View](expected/verify_angular_projection_gain.py.txt) |
| [P008](../volumes/Heisenberg_08.pdf#page=126), Section 5 | I | [verify_asymmetric_angular.py](checks/pressure/verify_asymmetric_angular.py) | Asymmetric angular comparison | 86.8 | [View](expected/verify_asymmetric_angular.py.txt) |
| [P024](../volumes/Heisenberg_06.pdf#page=88), Sections 3–6 | I | [verify_scalar_fock.py](checks/pressure/verify_scalar_fock.py) | Critical enclosure and onset constants | 409.7 | [View](expected/verify_scalar_fock.py.txt) |
| [P027](../volumes/Heisenberg_09.pdf#page=90), Section 1 | E | [verify_chromatic_cumulants.py](checks/pressure/verify_chromatic_cumulants.py) | Tree counts and signs on finite graphs and grids | 2.1 | [View](expected/verify_chromatic_cumulants.py.txt) |
| [P031](../volumes/Heisenberg_06.pdf#page=65), Section 6 | I | [verify_cold_bound.py](checks/pressure/verify_cold_bound.py) | Cold zero-field exclusion | 1.4 | [View](expected/verify_cold_bound.py.txt) |
| [P031](../volumes/Heisenberg_06.pdf#page=65), Section 6 and [O103](../volumes/Heisenberg_02.pdf#page=202), Sections 3–4 | I | [check_exact.py](checks/pressure/check_exact.py) | Independent cold-side and terminal checks | 2.4 | [View](expected/check_exact.py.txt) |
| [P032](../volumes/Heisenberg_06.pdf#page=231), Section 5 | I | [verify_cold_scalar.py](checks/pressure/verify_cold_scalar.py) | Curvature at larger coupling | 2.1 | [View](expected/verify_cold_scalar.py.txt) |
| [P044](../volumes/Heisenberg_08.pdf#page=135), Section 3 | E | [verify_crossing_gain.py](checks/pressure/verify_crossing_gain.py) | Crossing correction | 5.1 | [View](expected/verify_crossing_gain.py.txt) |
| [P045](../volumes/Heisenberg_06.pdf#page=132), [P115](../volumes/Heisenberg_08.pdf#page=156) and [P138](../volumes/Heisenberg_08.pdf#page=219) | E | [verify_structural.py](checks/pressure/verify_structural.py) | Finite examples of Casimir, rotation and ordered trace identities | 0.2 | [View](expected/verify_structural.py.txt) |
| [P052](../volumes/Heisenberg_08.pdf#page=141), Section 2 | E | [verify_double_swap.py](checks/pressure/verify_double_swap.py) | Double-swap correction | 0.6 | [View](expected/verify_double_swap.py.txt) |
| [P053](../volumes/Heisenberg_07.pdf#page=234), Section 5 | I | [verify_eight_edge.py](checks/pressure/verify_eight_edge.py) | Pressure comparison for β = 8.12–4√500/11 | 67.5 | [View](expected/verify_eight_edge.py.txt) |
| [P054](../volumes/Heisenberg_07.pdf#page=267), Sections 2 and 5 | I | [verify_eight_eighteen.py](checks/pressure/verify_eight_eighteen.py) | Pressure comparison for β = 8.16–8.18 | 148.3 | [View](expected/verify_eight_eighteen.py.txt) |
| [P055](../volumes/Heisenberg_07.pdf#page=239), Section 6 | I | [verify_eight_five.py](checks/pressure/verify_eight_five.py) | Pressure comparison for β = 8.00–8.05 | 67.1 | [View](expected/verify_eight_five.py.txt) |
| [P056](../volumes/Heisenberg_07.pdf#page=260), Section 6 | I | [verify_eight_sixteen.py](checks/pressure/verify_eight_sixteen.py) | Pressure comparison for β = 8.13–8.16 | 72.2 | [View](expected/verify_eight_sixteen.py.txt) |
| [P057](../volumes/Heisenberg_07.pdf#page=247), Section 6 | I | [verify_eight_ten.py](checks/pressure/verify_eight_ten.py) | Pressure comparison for β = 8.05–8.10 | 92.0 | [View](expected/verify_eight_ten.py.txt) |
| [P058](../volumes/Heisenberg_07.pdf#page=255), Section 5 | I | [verify_eight_twelve.py](checks/pressure/verify_eight_twelve.py) | Pressure comparison for β = 8.10–8.12 | 132.6 | [View](expected/verify_eight_twelve.py.txt) |
| [P059](../volumes/Heisenberg_06.pdf#page=195), Section 4 | I | [verify_eight_twenty_entropy.py](checks/pressure/verify_eight_twenty_entropy.py) | Pressure comparison for β = 8.18–8.20, entropy bounds | 10.4 | [View](expected/verify_eight_twenty_entropy.py.txt) |
| [P059](../volumes/Heisenberg_06.pdf#page=195), Sections 2 and 5 | I | [verify_eight_twenty.py](checks/pressure/verify_eight_twenty.py) | Pressure comparison for β = 8.18–8.20, localization and scalar bounds | 62.3 | [View](expected/verify_eight_twenty.py.txt) |
| [P060](../volumes/Heisenberg_06.pdf#page=214), Section 6 | I | [verify_eight.py](checks/pressure/verify_eight.py) | Pressure comparison for β = 7.90–8.00 | 67.0 | [View](expected/verify_eight.py.txt) |
| [P065](../volumes/Heisenberg_06.pdf#page=163), Section 4 | I | [verify_near_scalar.py](checks/pressure/verify_near_scalar.py) | Thermal residual below 10⁻⁸ for 1.69 ≤ g ≤ 1.70 | 0.6 | [View](expected/verify_near_scalar.py.txt) |
| [P066](../volumes/Heisenberg_06.pdf#page=170), Section 9 | I | [verify_extension.py](checks/pressure/verify_extension.py) | Pressure comparison for β = 7.00–7.10 | 10.0 | [View](expected/verify_extension.py.txt) |
| [P068](../volumes/Heisenberg_08.pdf#page=122), Section 4 | I | [verify_field_frame.py](checks/pressure/verify_field_frame.py) | Field frame | 7.5 | [View](expected/verify_field_frame.py.txt) |
| [P074](../volumes/Heisenberg_08.pdf#page=138), Section 3 | E | [verify_fourth_moment_gain.py](checks/pressure/verify_fourth_moment_gain.py) | Fourth-moment gain | &lt;0.1 | [View](expected/verify_fourth_moment_gain.py.txt) |
| [P079](../volumes/Heisenberg_06.pdf#page=221), Section 4 | I | [verify_fractional_twenty.py](checks/pressure/verify_fractional_twenty.py) | Fractional-power comparison through β = 8.20 | 897.9 | [View](expected/verify_fractional_twenty.py.txt) |
| [P084](../volumes/Heisenberg_08.pdf#page=61), Section 5 | I | [verify_full.cpp](checks/pressure/verify_full.cpp) | Box bounds for the stopping inequality | 3.7 | [View](expected/verify_full.cpp.txt) |
| [P084](../volumes/Heisenberg_08.pdf#page=61), Section 5 | I | [verify_full.py](checks/pressure/verify_full.py) | Box bounds for the stopping inequality | 13.8 | [View](expected/verify_full.py.txt) |
| [P085](../volumes/Heisenberg_08.pdf#page=29), Section 4 | I | [verify_fjump.py](checks/pressure/verify_fjump.py) | Tail and transport bounds at a full jump | 2.5 | [View](expected/verify_fjump.py.txt) |
| [P087](../volumes/Heisenberg_06.pdf#page=246), Sections 1–6 | E | [verify_full_support.py](checks/pressure/verify_full_support.py) | Additional rational full-support comparisons through β = 7.20 | &lt;0.1 | [View](expected/verify_full_support.py.txt) |
| [P091](../volumes/Heisenberg_08.pdf#page=113), Section 4 | I | [verify_global_curvature.py](checks/pressure/verify_global_curvature.py) | Scalar thermal curvature | &lt;0.1 | [View](expected/verify_global_curvature.py.txt) |
| [P100](../volumes/Heisenberg_08.pdf#page=24), Section 4 | I | [verify_jump.py](checks/pressure/verify_jump.py) | Transport bound for jump entropy | 0.2 | [View](expected/verify_jump.py.txt) |
| [P103](../volumes/Heisenberg_08.pdf#page=35), Section 3 | I | [verify_line.cpp](checks/pressure/verify_line.cpp) | Scalar Gaussian observation and line increments | 4.8 | [View](expected/verify_line.cpp.txt) |
| [P103](../volumes/Heisenberg_08.pdf#page=35), Section 3 | I | [verify_line.py](checks/pressure/verify_line.py) | Scalar Gaussian observation and line increments | 3.5 | [View](expected/verify_line.py.txt) |
| [P105](../volumes/Heisenberg_09.pdf#page=207), Section 4 | I | [verify_magnetic.cpp](checks/pressure/verify_magnetic.cpp) | Weighted Schur estimate for four ordered marks | 50.6 | [View](expected/verify_magnetic.cpp.txt) |
| [P118](../volumes/Heisenberg_06.pdf#page=262), Lemma 2.1 | E | [verify_P118.py](checks/independent/verify_P118.py) | Rational arithmetic of the three margins in the thermal Hessian estimate | &lt;0.1 | [View](expected/verify_P118.py.txt) |
| [P126](../volumes/Heisenberg_08.pdf#page=203), Section 2 | E | [verify_overlap_variation.py](checks/pressure/verify_overlap_variation.py) | Quadratic comparison under inverse mass variation | &lt;0.1 | [View](expected/verify_overlap_variation.py.txt) |
| [P131](../volumes/Heisenberg_08.pdf#page=229), Sections 2 and 3 | I | [verify_pauli.py](checks/pressure/verify_pauli.py) | Rank-one Gaussian exclusion through β = 9 | 49.4 | [View](expected/verify_pauli.py.txt) |
| [P139](../volumes/Heisenberg_08.pdf#page=234), Section 5 | I | [verify_radial.cpp](checks/pressure/verify_radial.cpp) | Radial bound for plane increments | 4.7 | [View](expected/verify_radial.cpp.txt) |
| [P139](../volumes/Heisenberg_08.pdf#page=234), Section 5 | I | [verify_radial.py](checks/pressure/verify_radial.py) | Radial bound for plane increments | 3.9 | [View](expected/verify_radial.py.txt) |
| [P142](../volumes/Heisenberg_07.pdf#page=194), Section 3 | I | [verify_rank_one_cap.py](checks/pressure/verify_rank_one_cap.py) | Rank-one bound | 0.2 | [View](expected/verify_rank_one_cap.py.txt) |
| [P143](../volumes/Heisenberg_08.pdf#page=240), Section 3 | I | [verify_rank.py](checks/pressure/verify_rank.py) | Entropy margins for a matrix subincrement | 8.3 | [View](expected/verify_rank.py.txt) |
| [P155](../volumes/Heisenberg_07.pdf#page=85), Section 4 | I | [verify_rotation_bound.py](checks/pressure/verify_rotation_bound.py) | Rotation weights | 12.2 | [View](expected/verify_rotation_bound.py.txt) |
| [P157](../volumes/Heisenberg_06.pdf#page=81), Section 3 | I | [verify_uniform_scalar.py](checks/pressure/verify_uniform_scalar.py) | Scalar uniformity | 4.3 | [View](expected/verify_uniform_scalar.py.txt) |
| [P157](../volumes/Heisenberg_06.pdf#page=81), Section 6 | I | [verify_scalar_upper.py](checks/pressure/verify_scalar_upper.py) | Auxiliary upper comparison | 16.0 | [View](expected/verify_scalar_upper.py.txt) |
| [P157](../volumes/Heisenberg_06.pdf#page=81), Sections 5–6 | I | [verify_scalar_crossing.py](checks/pressure/verify_scalar_crossing.py) | Auxiliary scalar crossing | 0.1 | [View](expected/verify_scalar_crossing.py.txt) |
| [P162](../volumes/Heisenberg_07.pdf#page=119), Section 2 | E | [verify_scalar_gap.py](checks/pressure/verify_scalar_gap.py) | Scalar deficit | 0.2 | [View](expected/verify_scalar_gap.py.txt) |
| [P163](../volumes/Heisenberg_07.pdf#page=100), Section 2 | I | [verify_rotation_spectrum.py](checks/pressure/verify_rotation_spectrum.py) | Spectral comparison | 3.3 | [View](expected/verify_rotation_spectrum.py.txt) |
| [P163](../volumes/Heisenberg_07.pdf#page=100), Section 3 | E | [verify_rotation_loops.py](checks/pressure/verify_rotation_loops.py) | Loop rotation | 1.1 | [View](expected/verify_rotation_loops.py.txt) |
| [P166](../volumes/Heisenberg_07.pdf#page=127), Section 3 | I | [verify_scalar_susceptibility.py](checks/pressure/verify_scalar_susceptibility.py) | Susceptibility nodes | 8.3 | [View](expected/verify_scalar_susceptibility.py.txt) |
| [P169](../volumes/Heisenberg_07.pdf#page=175) and [P176](../volumes/Heisenberg_07.pdf#page=188) | I | [verify_audit_oscillators.py](checks/pressure/verify_audit_oscillators.py) | Alternative oscillator nodes at β = 7.55 and 7.60 | 113.9 | [View](expected/verify_audit_oscillators.py.txt) |
| [P169](../volumes/Heisenberg_07.pdf#page=175) and [P176](../volumes/Heisenberg_07.pdf#page=188) | I | [verify_audit_spectrum.py](checks/pressure/verify_audit_spectrum.py) | Independent stationary spectral bounds at β = 7.55 and 7.60 | 296.2 | [View](expected/verify_audit_spectrum.py.txt) |
| [P169](../volumes/Heisenberg_07.pdf#page=175) and [P176](../volumes/Heisenberg_07.pdf#page=188) | I | [verify_audit_upper_76.py](checks/pressure/verify_audit_upper_76.py) | Rational comparison at 7.55 and 7.60 | 5.3 | [View](expected/verify_audit_upper_76.py.txt) |
| [P169](../volumes/Heisenberg_07.pdf#page=175), Section 7 | I | [verify_seven_fifty_five.py](checks/pressure/verify_seven_fifty_five.py) | Pressure comparison for β = 7.50–7.55 | 27.0 | [View](expected/verify_seven_fifty_five.py.txt) |
| [P170](../volumes/Heisenberg_07.pdf#page=168), Section 7 | I | [verify_seven_five.py](checks/pressure/verify_seven_five.py) | Pressure comparison for β = 7.40–7.50 | 12.5 | [View](expected/verify_seven_five.py.txt) |
| [P171](../volumes/Heisenberg_07.pdf#page=160), Section 7 | I | [verify_seven_four.py](checks/pressure/verify_seven_four.py) | Pressure comparison for β = 7.20–7.40 | 7.4 | [View](expected/verify_seven_four.py.txt) |
| [P172](../volumes/Heisenberg_07.pdf#page=223), Section 6 | I | [verify_seven_nine.py](checks/pressure/verify_seven_nine.py) | Pressure comparison for β = 7.75–7.90 | 45.7 | [View](expected/verify_seven_nine.py.txt) |
| [P173](../volumes/Heisenberg_07.pdf#page=181) | I | [verify_seven_plus.py](checks/pressure/verify_seven_plus.py) | Pressure comparison for β = 7.00–7.04, auxiliary overlap | 3.8 | [View](expected/verify_seven_plus.py.txt) |
| [P174](../volumes/Heisenberg_07.pdf#page=204), Section 5 | I | [verify_seven_seven.py](checks/pressure/verify_seven_seven.py) | Pressure comparison for β = 7.65–7.70 | 31.0 | [View](expected/verify_seven_seven.py.txt) |
| [P175](../volumes/Heisenberg_07.pdf#page=209), Section 6 | I | [verify_seven_seventy_five.py](checks/pressure/verify_seven_seventy_five.py) | Pressure comparison for β = 7.70–7.75 | 14.4 | [View](expected/verify_seven_seventy_five.py.txt) |
| [P176](../volumes/Heisenberg_07.pdf#page=188), Section 6 | I | [verify_seven_six.py](checks/pressure/verify_seven_six.py) | Pressure comparison for β = 7.55–7.60 | 14.6 | [View](expected/verify_seven_six.py.txt) |
| [P177](../volumes/Heisenberg_07.pdf#page=197), [P174](../volumes/Heisenberg_07.pdf#page=204) and [P175](../volumes/Heisenberg_07.pdf#page=209) | I | [verify_audit_extensions.py](checks/pressure/verify_audit_extensions.py) | Independent oscillator and spectral tests at β = 7.65, 7.70 and 7.75 | 103.5 | [View](expected/verify_audit_extensions.py.txt) |
| [P177](../volumes/Heisenberg_07.pdf#page=197), Section 6 | I | [verify_seven_sixty_five.py](checks/pressure/verify_seven_sixty_five.py) | Pressure comparison for β = 7.60–7.65 | 26.4 | [View](expected/verify_seven_sixty_five.py.txt) |
| [P178](../volumes/Heisenberg_06.pdf#page=206) | E | [verify_angle_gain.py](checks/pressure/verify_angle_gain.py) | Supplementary angular margins in the regime of P178 | &lt;0.1 | [View](expected/verify_angle_gain.py.txt) |
| [P178](../volumes/Heisenberg_06.pdf#page=206), Section 7 | I | [verify_seven_two.py](checks/pressure/verify_seven_two.py) | Pressure comparison for β = 7.10–7.20 | 6.6 | [View](expected/verify_seven_two.py.txt) |
| [P179](../volumes/Heisenberg_07.pdf#page=40), Section 4 | I | [verify_sharp_curvature.py](checks/pressure/verify_sharp_curvature.py) | Refined curvature | 1.3 | [View](expected/verify_sharp_curvature.py.txt) |
| [P184](../volumes/Heisenberg_07.pdf#page=215), Section 4 | E | [verify_skew.py](checks/pressure/verify_skew.py) | Skew part | &lt;0.1 | [View](expected/verify_skew.py.txt) |
| [P201](../volumes/Heisenberg_08.pdf#page=207), Section 3 | I | [verify_order.py](checks/pressure/verify_order.py) | Rational upper bounds for a squared thermal response | &lt;0.1 | [View](expected/verify_order.py.txt) |
| [P203](../volumes/Heisenberg_06.pdf#page=98), Sections 2–3 | I | [verify_stable_zero.py](checks/pressure/verify_stable_zero.py) | Stable zero-field equation | 0.3 | [View](expected/verify_stable_zero.py.txt) |
| [P206](../volumes/Heisenberg_07.pdf#page=231), Section 1 | I | [verify_static_projection.py](checks/pressure/verify_static_projection.py) | Static projection | 3.4 | [View](expected/verify_static_projection.py.txt) |
| [P208](../volumes/Heisenberg_07.pdf#page=113), Section 2 | I | [verify_stationary_spectrum.py](checks/pressure/verify_stationary_spectrum.py) | Stationary spectra | 5.6 | [View](expected/verify_stationary_spectrum.py.txt) |
| [P208](../volumes/Heisenberg_07.pdf#page=113), Sections 3–4 | E | [verify_stationary_loops.py](checks/pressure/verify_stationary_loops.py) | Stationary loop comparison | 2.2 | [View](expected/verify_stationary_loops.py.txt) |
| [P221](../volumes/Heisenberg_06.pdf#page=75), Section 5 | I | [verify_transition.py](checks/pressure/verify_transition.py) | Crossing inequalities | 0.4 | [View](expected/verify_transition.py.txt) |
| [P223](../volumes/Heisenberg_07.pdf#page=218), Section 4 | E | [verify_two_loops.py](checks/pressure/verify_two_loops.py) | Two-loop bound | 3.3 | [View](expected/verify_two_loops.py.txt) |
| [P230](../volumes/Heisenberg_07.pdf#page=233), Section 1 | E | [verify_weighted_two_loops.py](checks/pressure/verify_weighted_two_loops.py) | Weighted two-loop gain | &lt;0.1 | [View](expected/verify_weighted_two_loops.py.txt) |
| [T049](../volumes/Heisenberg_17.pdf#page=51), Section 4 | I | [verify_wall_reality.cpp](checks/angles/verify_wall_reality.cpp) | Weighted Schur sum and endpoint Fourier sum | 52.2 | [View](expected/verify_wall_reality.cpp.txt) |
| [T052](../volumes/Heisenberg_18.pdf#page=135) | E | [check_moderate.py](checks/angles/check_moderate.py) | Moderate-deviation expansion coefficients | 1.7 | [View](expected/check_moderate.py.txt) |
| [T055](../volumes/Heisenberg_18.pdf#page=94) | E | [check_sixth.py](checks/angles/check_sixth.py) | Sixth-order costs and spectral share | 0.9 | [View](expected/check_sixth.py.txt) |
| [T061](../volumes/Heisenberg_19.pdf#page=56), Lemma 1.1 | E | [check_arc_bound.py](checks/probes/check_arc_bound.py) | Secant arc and pair-square bounds | 0.1 | [View](expected/check_arc_bound.py.txt) |
| [T062](../volumes/Heisenberg_19.pdf#page=60), Lemma 2.2 | E | [verify_moments.py](checks/probes/verify_moments.py) | Rational inverse and correction bounds for the moment probe | 1.5 | [View](expected/verify_moments.py.txt) |
| [U012](../volumes/Heisenberg_12.pdf#page=86), Theorem 1 | E | [check_replicas.py](checks/dynamics/check_replicas.py) | Bernstein coefficients and rational susceptibility cutoff | &lt;0.1 | [View](expected/check_replicas.py.txt) |

## Exploratory programs

These programs are excluded from the default verification run. Their outputs are diagnostic.

| Location | Program | Scope |
|---|---|---|
| [Chapter 13](../volumes/Heisenberg_01.pdf#page=138) | [check_overlap.py](checks/polynomial/check_overlap.py) | Repeated-site and distinct-site readout terms |
| [Chapter 14](../volumes/Heisenberg_01.pdf#page=143) | [check_integrability.py](checks/polynomial/check_integrability.py) | Sign partitions and small-spin diagonalization |
| [Chapter 14](../volumes/Heisenberg_01.pdf#page=143) | [check_radial_integrability.py](checks/polynomial/check_radial_integrability.py) | Radial moment test at small orders |
| [Chapter 23](../volumes/Heisenberg_01.pdf#page=221) | [check_swap.py](checks/polynomial/check_swap.py) | Interchange, transposition Laplacian and second moment |
| [N004](../volumes/Heisenberg_16.pdf#page=5) | [check_chaos.py](checks/diagrams/check_chaos.py) | Gaussian polynomial compression compared with quadrature |
| [N027](../volumes/Heisenberg_16.pdf#page=19) | [check_vacuum.py](checks/diagrams/check_vacuum.py) | Oscillator truncation compared with Gaussian quadrature |
| [O051](../volumes/Heisenberg_04.pdf#page=220) | [loop_check.py](checks/contact/loop_check.py) `128 50000` | Seeded loop trace at six temperatures |
| [O057](../volumes/Heisenberg_04.pdf#page=175) | [verify_swaps.py](checks/states/verify_swaps.py) | Likelihood for repeated bond-swap measurements |
| [O109](../volumes/Heisenberg_04.pdf#page=237) | [branch_check.py](checks/contact/branch_check.py) | Limiting stationary values on the two sphere branches |
| [P082](../volumes/Heisenberg_10.pdf#page=44) | [verify_frequency_tests.py](checks/pressure/verify_frequency_tests.py) | Finite-state entropy, twist and Fourier checks |
| [P094](../volumes/Heisenberg_08.pdf#page=177) and [P220](../volumes/Heisenberg_15.pdf#page=212) | [verify_trace_expansion.py](checks/pressure/verify_trace_expansion.py) | Second-order shift and oriented cycle derivatives on finite examples |
| [P133](../volumes/Heisenberg_10.pdf#page=217) and [P137](../volumes/Heisenberg_10.pdf#page=227) | [verify_dense.py](checks/pressure/verify_dense.py) | Small matrix tests of purification and pinning identities |
| [P228](../volumes/Heisenberg_09.pdf#page=131) | [verify_weak_pieces.py](checks/pressure/verify_weak_pieces.py) | Compensated covariance derivatives at two field coordinates |
| [S001](../volumes/Heisenberg_17.pdf#page=23) | [check_angular.py](checks/angles/check_angular.py) | Three-site Haar integral in quaternion coordinates |
| [S006](../volumes/Heisenberg_17.pdf#page=82) | [check_johnson.py](checks/angles/check_johnson.py) | Balanced-slice compression, edge and trace |
| [T001](../volumes/Heisenberg_17.pdf#page=95), [T009](../volumes/Heisenberg_16.pdf#page=138) | [check_weighted_trace.py](checks/probes/check_weighted_trace.py) | Weighted Jacobi quadrature on a temperature interval |
| [T005](../volumes/Heisenberg_17.pdf#page=98) | [check_sector_prefix.py](checks/probes/check_sector_prefix.py) | Sector decomposition and Jacobi cofactor |
| [T005](../volumes/Heisenberg_17.pdf#page=98), [T009](../volumes/Heisenberg_16.pdf#page=138) | [heisenberg_lanczos.py](checks/probes/heisenberg_lanczos.py) `--n 8 --beta 8.2 --check` | Lanczos pressure and finite spin-matrix comparison |
| [T006](../volumes/Heisenberg_16.pdf#page=144), [T019](../volumes/Heisenberg_16.pdf#page=162) | [check_pure_probe.py](checks/probes/check_pure_probe.py) | Wick contractions and collision purity of the block seed |
| [T020](../volumes/Heisenberg_16.pdf#page=166) | [check_Bell_flags.py](checks/probes/check_Bell_flags.py) | Bell normalization and color regression |
| [T022](../volumes/Heisenberg_17.pdf#page=151) | [verify_orbit_and_spheres.py](checks/angles/verify_orbit_and_spheres.py) | Orbit expansion coefficients and small-system tests |
| [T026](../volumes/Heisenberg_17.pdf#page=139) | [check_stein.py](checks/angles/check_stein.py) | Two-jump Gaussian integration identities |
| [T040](../volumes/Heisenberg_18.pdf#page=108) | [check_caps.py](checks/angles/check_caps.py) | Cap derivative and endpoint expansions |
| [T047](../volumes/Heisenberg_18.pdf#page=172) | [check_cold_second_term.py](checks/angles/check_cold_second_term.py) | Oscillator cutoff for the cold scalar trial |
| [T064](../volumes/Heisenberg_19.pdf#page=71), [T065](../volumes/Heisenberg_19.pdf#page=75) | [check_contrasts.py](checks/probes/check_contrasts.py) | Odd contrasts and chiral dimer measurements |
| [U001](../volumes/Heisenberg_16.pdf#page=181), [U005](../volumes/Heisenberg_16.pdf#page=173) | [check_filters_quartic.py](checks/dynamics/check_filters_quartic.py) | Quartic pressure and local filter identities |
| [U002](../volumes/Heisenberg_16.pdf#page=177), Section 4 | [check_pair_creation.py](checks/dynamics/check_pair_creation.py) | Normal ordering of the Pauli pair-creation operator |
| [U008](../volumes/Heisenberg_19.pdf#page=34), Theorem 5.3 | [verify_field.py](checks/dynamics/verify_field.py) | Field dependence of the second coefficient |
| [W001](../volumes/Heisenberg_17.pdf#page=39) | [verify_wall.py](checks/angles/verify_wall.py) | Finite spectral-wall and tilted Gaussian identities |

## Supporting programs

| Location | Program | Scope |
|---|---|---|
| [A150](../volumes/Heisenberg_06.pdf#page=252), Section 5 | [export_A150.py](checks/independent/export_A150.py) | Optional regeneration of the coefficient table and binary subdivision |
| [P024](../volumes/Heisenberg_06.pdf#page=88), Sections 3–6 | [verify_scalar_fock.cpp](checks/pressure/verify_scalar_fock.cpp) | Integer oscillator certificates called from verify_scalar_fock.py |

