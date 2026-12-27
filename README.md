# No-arbitrage constrained calibration of Heston and double Heston models on FX data

MATLAB code for calibrating the Heston and double Heston stochastic volatility models to a EUR/USD option surface, with and without static no-arbitrage constraints (calendar spread, vertical spread, butterfly spread, local volatility/Dupire), on both the vega-weighted option price and the implied volatility. This is the code behind the results in the accompanying paper.
See: https://papers.ssrn.com/sol3/papers.cfm?abstract_id=7855220

## Requirements

- MATLAB (developed and tested on R2024b)
- Optimization Toolbox (`fmincon`)
- Financial Toolbox (`blsimpv` and related functions)
- Curve Fitting Toolbox (used by the ATM variance/skew fit in the initial guess)
- Parallel Computing Toolbox (optional; used for parallel gradient evaluation if available)

## Quick start

1. Open `Main.m` and set, near the top of the file:
   - `baseName`: prefix used for the log file (`<baseName>.txt`) and the saved workspace (`<baseName>.mat`);
   - `N`: `1` for Heston, `2` for double Heston;
   - `price_cal` / `vol_cal`: calibrate on vega-weighted prices or on implied volatility (mutually exclusive);
   - `Price_constr` / `Vol_constr`: include the no-arbitrage constraints in the price or volatility calibration;
   - `TauStart` / `TauEnd`: range of quoted maturities to include.
2. Run `Main.m`. It loads and processes the market data, runs the calibration through `Calibrator.m`, and produces the plots in `Plots.m`.
3. Results are written to the current folder: a `.txt` log (solver output and summary errors) and a `.mat` file with the full workspace, both named after `baseName`.

## Folder structure

```
Main.m                  entry point: configuration, then calls the three steps below
LoadMarketData.m         reads the raw quotes and rates from Data/
DataProcess.m             converts delta-quoted vols to a strike grid, builds price/vega surfaces
Calibrator.m              sets up and runs fmincon for the selected model/objective/constraints
Plots.m                   plots of the calibrated surfaces, ATM curves, iteration history, etc.

Data/                     market data (EUR/USD spot, EUR and USD OIS curves, vol surface);
                           synthetic/illustrative, see "Data" below

Function/                 pricing engine and objective/constraint functions
  pricer.m                  Heston/double Heston European option pricing (Fourier/Plancherel)
  charFun.m                 characteristic functions (deterministic interest rates only; 
  payoff.m                  Fourier transform of the (un)truncated payoff and residue terms
  pricerSettings.m          payoff, damping, grid and moment-constraint settings of the pricer
  InitialGuess.m             educated initial guess from ATM variance and skew fits
  objfun_and_constraints_price.m   loss + no-arbitrage constraints on prices
  objfun_and_constraints_vols.m    loss + no-arbitrage constraints on implied volatility
  ATM_curves.m                ATM variance/skew/curvature of a given parameter vector
  make_cached_objfun.m, make_cached_objcon_price.m, make_cached_objcon_vol.m
                               cache the pricing call shared between objective and constraints
  saveIterStep1.m, saveIterStep2.m   fmincon OutputFcn used to log iteration-by-iteration history
  getFieldSafe.m              small helper for optional struct fields

Plot and Others/          plotting and analysis scripts, not part of the calibration pipeline
  Contourplot/               2D loss-surface contour plots around the optimum (price and
                              volatility objectives overlaid), with the educated guess, the
                              best random guess and the two optima marked
  Random/                    Sobol-sequence random search over the parameter space, used to
                              compare the educated guess against random initial points and to
                              count no-arbitrage violations across the search region;
                              nonlcon_prices_check.m / nonlcon_vols_check.m are standalone
                              copies of the constraint functions used to scan a parameter
                              vector without running a calibration
  Other/Def/                 ATM variance/skew/curvature plots (ATM_educated_guess.m),
                              vega-weighted price and loss comparison plots, and
                              recompute_theta0_loss.m, which recomputes the pure (non
                              regularised) loss at the initial guess the same way Calibrator.m
                              computes it at the optimum, for a fair comparison between the two
```

## Data

The files in `Data/` are synthetic data, not the data used in the paper.
