# Plan for the line-shape study

Date: 2026-11-26

Written before these results existed. The pre-registered nominal fit, the systematic variants and their numbers are unchanged.

## Question
The nominal fit is 0.40 GeV below the PDG mass. Can a signal shape with a low-mass tail (for radiation from the muons), and a momentum scale correction from the J/psi, explain the gap?

## Method
- Same events as the nominal fit: same selection, range 70 to 110 GeV, unbinned extended likelihood, and an exponential background.
- New signal shape: a non-relativistic Breit-Wigner (half width = PDG width / 2, fixed) convolved with a Crystal Ball resolution function (mean 0, width sigma, tail parameter beta, power n), normalized on the fit range. Free: mass, sigma, beta, background slope and both yields.
- Fits:
  1. Breit-Wigner x Crystal Ball, n = 3 (the same n as the project's J/psi fit).
  2. The same with n = 1.5.
  3. The same with n = 10.
  4. Nominal Voigt fit with every mass scaled by k = PDG J/psi mass / fitted J/psi mass.
  5. Fit 1 with every mass scaled by k.
- For each: mass, statistical error, the difference from PDG, goodness of fit (Pearson chi-square, the same method as the nominal fit), and fit status.
- These fits are a study of the line shape. They do not replace the nominal result. I report them whatever they show.
