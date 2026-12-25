# Robust, comorbidity-aware lifestyle interventions for MCI on a Boolean network

Code and results for the paper

> Clinton Kayoh and Samuel Zelibe, *Comorbidity-Aware Optimisation of Personalised Lifestyle Interventions for Mild Cognitive Impairment on a Data-Derived Boolean Network*.

The model is the 15-node Boolean network of daily-living behaviours and mild cognitive impairment (MCI) of
Dinwoodie (2016), learned from in-home sensor data of the ISAAC ageing study. For every possible
MCI-positive behavioural profile (16,384 "patients") we find the cheapest set of up to four healthy habits
that steers the network to MCI-free behaviour. Costs depend on the patient's comorbidities (arthritis,
insomnia). There are four success criteria:

| Criterion | A plan succeeds if ... |
|---|---|
| Nominal | the synchronous dynamics end in an attractor with MCI off |
| Timing-robust | the nominal criterion holds AND every attractor reachable under asynchronous updating has MCI off |
| Model-robust | the nominal criterion holds in the network and in all 70 "stuck-at" variants (one input of one rule fixed to 0 or 1) |
| Combined | the timing-robust criterion holds in the network and in all 70 variants |

The criteria are nested: combined implies timing-robust and model-robust, each of which implies nominal.
Percentages refer to the 16,384 equally weighted MCI-positive Boolean profiles, not to a patient population.

Everything is solved exactly by enumeration in C. A time-expanded MILP (Python, PuLP + HiGHS) solves the
same problem for networks too large to enumerate, and is validated against the enumeration.

## Repository layout

```
data/dinwoodie_life.bnet        the network (Dinwoodie 2016, Figure 4), BoolNet/.bnet format
c/mci_core.h                    network, intervention options and costs, sync and async classifiers
c/analysis.c                    main analysis: all criteria x comorbidity profiles, critical links, cost sensitivity
c/tolerance_sweep.c             model-robust criterion tolerating k failing variants; character of the variants
c/intervention_set.c            sensitivity to the set of allowed interventions
c/two_errors.c                  robustness to two simultaneous stuck-at errors (2,451 networks)
c/critical_links.c              leave-one-variant-out: which uncertain link forces two-habit plans, and why
c/exact_fixedpoint.c            exact model-robust optimum with a fixed-point goal (used to validate the MILP)
c/transient_length.c            longest transient into a fixed point (sets the exact MILP horizon)
c/dump_async.c                  asynchronous classification of every state (for the independent check)
c/exploratory_with_compuse.c    shows why "computer use" is excluded as an intervention
python/bnet.py                  .bnet reader and Boolean evaluation
python/common.py                shared set-up: allowed habits, costs, edge-removal variants
python/milp.py                  time-expanded MILP for minimum-cost persistent intervention
python/network_check.py         reproduces Dinwoodie's attractor counts and basin size
python/check_async.py           independent Python check of the C asynchronous classifier
python/validate_milp_nominal.py MILP vs enumeration, nominal criterion
python/validate_milp_robust.py  MILP vs enumeration, model-robust criterion (70 variants)
python/make_figures.py          Figures 1-3 of the paper
results/                        outputs of every program, as used in the paper
results/random_costs.csv        the 40 random cost vectors of the sensitivity analysis (read by c/analysis.c)
paper/                          LaTeX source, figures and PDF
run_all.sh                      reproduces everything
```

## Reproducing the results

Requirements: `gcc`, Python 3.10+, Graphviz (`dot`, figures only), and

```
pip install -r requirements.txt
```

Then

```
./run_all.sh
```

This takes about an hour on a laptop; most of the time is the robust MILP validation. Each program can also
be run on its own; see the comments in `run_all.sh` for which table or section each one produces.

Note: PuLP 2.9 is pinned because PuLP 3/4 changed the variable API.

## Main findings

* Nominal model: no patient needs more than one habit; mean cost 0.38.
* Combined robustness: 55% of profiles need two habits; mean cost 3.68.
* Comorbidities matter mainly once robustness is required (cost of arthritis + insomnia: 0.75 nominal, 7.18 combined).
* Personalisation saves 1.04 to 6.62 effort units per profile compared with the best one-size-fits-all plan.
* The whole need for a second habit comes from one uncertain link: the protective effect of fast walking (`wsq3`) on MCI.
  Tolerating failure in a single variant removes every two-habit plan for profiles without comorbidity.

## References

* Dinwoodie, I. H. (2016). Computational methods for asynchronous basins. *Discrete and Continuous Dynamical Systems - Series B*, 21(10), 3391-3405. https://doi.org/10.3934/dcdsb.2016103

## Licence

MIT (see `LICENSE`).
