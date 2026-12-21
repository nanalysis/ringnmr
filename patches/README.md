# Patches

Experiment patches kept out of the build. Each applies to the commit named
below and is not meant to be merged.

## clore_form_ablation.patch

Adds a `CLORE_FORM` constant to `MFModelIso2sf` that switches the extended
model-free spectral density from the product (four-Lorentzian) form to the
Clore et al. (1990) three-Lorentzian form: term 3 loses its `ss2` factor and
term 4 is dropped. The product form has an exact `(sf2, tau_f) <-> (ss2,
tau_s)` channel symmetry; Clore's does not, so the switch tests whether that
symmetry is what limits parameter recovery.

Applies to `5093a408`, and still applies cleanly after the collapse hoist in
`a3e615cf`. Verified 18 December 2026.

    git apply patches/clore_form_ablation.patch

**Result: the symmetry is not the mechanism.** Against `pars115r1` vs
`pars115clore`, ten seeds each, relabelling moved only 2 to 3 of 310 fits and
the tau_f slope went 0.602 to 0.584. Paired by seed every parameter is a clean
null (all |t| < 2 bar one trivial 2e-6 difference in sf2/Conventional). The
Conventional arm is unaffected because only 10 of its 800 residue-seeds have
both channels live. Revert after use; the switch must not reach a release.
