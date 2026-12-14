# waves-theory: regular wave theories against the exact wave

Verification (exact answers, no experiment) of `fluidcraft-waves`, the wave library the VOF
wave inlet and forcing zones use.

* **Stream-function waves** (Rienecker & Fenton 1981, Fenton 1988) are solved by Newton's
  method on the surface conditions at N+1 points, with the height raised in steps and the
  number of Fourier terms raised until the last surface coefficient is below 1e-7 of the
  first. Checked between the collocation points: the kinematic condition (by c·kH) and the
  Bernoulli condition in the wave frame (by gH) hold to 1e-6 for five waves from deep water
  to kd = 0.31 (H/d = 0.4).
* **Stokes 5th order** (Fenton 1985): its difference from the stream-function wave (surface,
  velocity under the surface, wave number) falls as ε⁵ relative to the height: observed orders
  5.0, 5.0 and 5.1 at kd = 1.2, 1.1 and 16. A wrong coefficient at order n would show as
  order n − 1, so every coefficient up to 5th order is confirmed. Its return current (D2, D4)
  agrees with the stream function to 0.02 %.
* **Stokes 2nd order** converges at order 2.
* **Breaking limit** (Fenton 1990 fit to Williams 1981): H/λ → 0.1411 in deep water,
  H/d → 0.833 for long waves; a stream-function wave above it is refused with a message.
* **Automatic theory**: the simplest theory within 2 % of the stream-function wave (crest,
  trough, crest velocity, wave length). A 5 cm, 8 s wave in 100 m: linear; an 8 m, 9 s wave in
  200 m: Stokes 5th order (linear 5 % off); a 1.5 m, 12 s wave in 5 m (Ursell 89): stream
  function (Stokes 5th 56 % off).

No code of other wave or CFD programs was used; the coefficients are from the paper and are
confirmed by the convergence order above.

Run: `cargo test -p fluidcraft-waves --release --test theories -- --nocapture`.
