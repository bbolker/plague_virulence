# To do

##### 2026 Dec 02 (Wed)

Should we also consider heterogeneity-motivated incidence functions? 

JD thinks we should start with density-based incidence functions β(N) SI/N, where β(N) is discussed on the pages below.

We want to move towards spending less time talking about analytical approximations, and more time exploring parameter space. Analytical approximations might or might not be an effective way of doing that.

YZ to make a new repo and share. We will go through and wordsmith (discussing meso-scale changes by email), with Todd starting next week, and passing to David, Jonathan, Ben, Yuyang.

Submit by 30 January

[Parsons and Gandon branching](https://doi.org/10.1098/rsif.2025.0060)
* Augmented ODEs for burnout probabilities!

Parameters: R0; ρ, θ (replenishment); K.
Landscape: a, S
New: h (and maybe need to explore three categories)

## 22 November 2026

* finish the burnout-extension paper! finalize the version for YZ's thesis, then work on any changes we want for submission (motivation from plague virulence problems, wordsmithing, anything required for journal formats). Bull Math Biol? 
* **incidence functions**:
   * JD’s [old incidence
stuff](http://dushoff.github.io/notebook/outputs/incfuns.comb.jax.html),
plus [(code only) the new “hazard”
approach.](https://github.com/dushoff/notebook/blob/master/incidence.R)
   * extend the burnout expressions to allow for alternate incidence functions. We probably *don't* want to write a whole separate paper (that would be many pages long) with all the new derivations; we're more interested in what the qualitative changes are. Compare analytical and computational results ... (gets a little bit annoying because we have yet another parameter dimension to compare across -- maybe restrict to logistic demography?) (K, R0, rho, theta [demography shape], initial conditions ... plus several separate functional forms ("hazard", "power-law", "saturating") + half-maximum parameter. Either completely stochastic or hybrid, i.e. integrate the ODE until the trough, then do the branching-process calculation ... (if we go hybrid, would probably need to do at least some checks ... not obvious whether we should even bother with hybrid ...)
   * go back to the question about evolution and metapopulations:
       * 'transition' simulations (see below)
* read and compare papers by Keeling (2000), Keeling and Gilligan (2000a, 2000b)
   * functional forms do they use? do they use a difference incidence function?
   * what parameters do they use?

* Note (from King et al 2009 _Am Nat_): Keeling (2000) examined the mathematical underpinnings of the invasion-persistence trade-off in infinite metapopulations. He showed that, in competition between a highly transmissible but extinction-prone strain and a strain that is less prone to extinction but is also less transmissible, evolution may favor either strain, depending on within-patch relative competitive ability, patch-level relative extinction rate, and degree of stochasticity (itself related to patch size).  (The citation is: Keeling, M. 2000. Evolutionary trade-offs at two time-scales: competition versus persistence. Proceedings of the Royal Society B: Biological Sciences 267:385–391.)
* investigation of Keeling-Gilligan parameters, model structures is here: https://github.com/bbolker/plague_kg_comp

## 3 November 2026

* getting invasion of high-R0 resident by low-R0 invader is hard, in the ranges where the resident can persist at intermediate metapopulation occupancy: consider a 'transition' run, where we adapt $K$ and $\alpha$ logistically from high values (early-pandemic) to low values (late-pandemic), with a constant mutational input/immigration of lower-R0 strains; can we get a high- to low-R0 strain emergence/transition in this way?
   * e.g. four-parameter logistic: `alpha = alpha_high + (alpha_high-alpha_low)*(1+exp(-(t-t_center)/scale))`: `alpha_high` is starting value, `alpha_low` is ending value, `t_center` is the middle of the transition, `scale` (years) determines the speed of the transition.  Similarly for `K`.
   * simulating mutation as a constant 'immigration rate' of the low-virulence strain
   * a more thorough mutation model (which we probably don't to bother with!!) would keep an entire distribution of virulence values, e.g. compare Park and Bolker HIV virulence paper), essentially a PDE with diffusion in the virulence dimension
* revisit questions of metapopulation persistence; e.g. Keeling and Gilligan 2000 have a model that purportedly enables metapopulation persistence robustly
   
   * DJDE thinks the parameters are cherry-picked
	   * which ones/how?
	   * how do these parameters compare with the ones that Daniel Park collected for the transmission-modality exploration? (See BMB's `louseplague` repo ...) What happens if we simulate epidemics across samples from DP's priors?
* explore https://github.com/flmnh-ai/yersinia for code sources
* check KG's equations - is there a typo in the resistant-rat-reproduction equation?

## older

* implement thinning more generally (check consistency throughout for scaling by dt or not)
* update euler examples; thin properly, summarize before storing (thin as part of discrete_run?)
* discuss trough-run output
    * interpolate between leaky-bucket and logistic equation?
    * `r*S*(1-S/K)` vs `r*(K-S)` 
    * (**not** theta-logistic)
    * non-dimensionally, this is `x*(1-x)` vs `(1-x)`; dimensionally, `r*K*(S/K)*(1-S/K)` vs `r*K*(1-S/K)`. So `r*K*(S/K)^theta*(1-S/K)` recovers leaky-bucket as `theta → 0` and logistic as `theta → 1` (need to be a little careful implementing this with the special case of `S=0, theta = 0` (`0^0 = 1` in IEEE 754, which is actually what we want in this case ...)
* seasonality!  (see @krauerInfluenceTemperatureSeasonality2021)
* keep working on single-patch-introduction PIP runs
* direct solution of deterministic metapop model??? does it collapse?

* implement non-extinction variant, compare with extinction-allowed (strength of burnout mechanism)
* implement power-law or saturating $R_0(N)$, i.e.  ?
* think about an invasibility expression: if we know patch occupancy and S/I distributions of resident, can we calculate invasion, or do extinction dynamics etc. make expectations of instantaneous growth rate irrelevant?
* sensitivity to $r$?
* test ODE with euler integrator (pass through to deSolve)? allow switch to disable hazard correction in stoch models?

### code

* refactor two-strain delay to be part of discrete_run (chunked run), rather than part of model definition (helps with trough calculations as well)
* refactor stop_condition to allow calculations based on more than last row (current state) alone: parameters (e.g. -> equilibrium values), derivative, complete trajectory? (for trough runs, want to know if we're beyond `t_Seq`)
* lightweight S3 code for odin runs (print, plot methods ...); store parameter values as attributes. Make sure this propagates e.g. for multi-sample runs to summary?
* prototype and benchmark hybrid deterministic (above threshold)/stochastic (below threshold) model
* create dedicated single-strain model (doesn't help that much)
* instrument runs to record r(t), foi(t), etc. (to understand invasion criteria etc.)
* makestuff/shellpipes?
   * sort out working-directory stuff (package??)
   * interference between shellpipes/makestuff and command-line args?
* profiling macpan2 runner
* lay out/test mechanisms: dens-indep R0, fixed N, extinction-independent ... ?
* better stochastic (+/-) dynamics (cleaner, avoid clamping in macpan2)

Note effects of [1] generation interval/infectious period distribution; [2] demography (SIR w/ constant (leaky-bucket) vital dynamics vs SIRS vs SID w/ logistic growth) [3] ??

  Chose r=0.125 on the basis of intrinsic rat pop growth rates of 3-5/year; generation time of plague 10-20 days; `3/365*15 ~ 0.125`.

  Linear growth rate would be equal to death rate, in disease generation times (== epsilon); death rate is about 1 (lifespan == 1 year), so approx 1/3 of r == 0.04 (maybe less, 15 is on the high end)

## old

* tweak poisson/sim.R; allow sim prefix
* allow burnout in poisson sim?
* check Levine and Earn for two-strain final info
* run odin two-strain for burnout calcs? (with vital dynamics, with some rubric for finding first trough)
* compare with YZ computations?

* Go back and compare analytical results ...
* miscellaneous thoughts
    * flea travel/colonization decoupled from rat movement?
    * estimate coupling (somehow) from plague movement? (Fisher equation etc)
    * how strongly can we assume that transmission is decoupled from infectious period/rat survival?
    * look over Keeling and Gilligan (see `notes/keeling_gilligan_plan.md`)
    * are we off-base in not considering the sylvatic component? https://journals-asm-org.libaccess.lib.mcmaster.ca/cms/10.1128/aem.01658-25/asset/48d7afed-77ed-4bea-9292-91ec846f371d/assets/images/large/aem.01658-25.f001.jpg
