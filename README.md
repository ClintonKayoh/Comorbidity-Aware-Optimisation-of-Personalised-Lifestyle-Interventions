# Comorbidity-aware lifestyle interventions for MCI on a Boolean network

Code and results for the paper

> Samuel C. Zelibe and Clinton O. Kayoh, *Comorbidity-Aware Optimisation of Personalised Lifestyle Interventions for Mild Cognitive Impairment on a Data-Derived Boolean Network*.

The model is the 15-node Boolean network of daily-living behaviours and mild cognitive impairment (MCI) of
Dinwoodie (2016), learned from in-home sensor data of the ISAAC ageing study. For every possible
MCI-positive behavioural profile (16,384 "patients") we find the cheapest set of up to four healthy habits
that steers the network to MCI-free behaviour. Costs depend on the patient's comorbidities (arthritis,
insomnia). There are four success criteria:

| Criterion | A plan succeeds if ... |
|---|---|
| Nominal | the synchronous dynamics end in an attractor with MCI off |
| Timing-robust | the nominal criterion holds AND every attractor reachable under asynchronous updating has MCI off |
| Model-robust | the nominal criterion holds in the network and in every stuck-at variant (one input of one rule fixed to 0 or 1) |
| Combined | the timing-robust criterion holds in the network and in every variant |

The criteria are nested: combined implies timing-robust and model-robust, each of which implies nominal.
Percentages refer to the 16,384 equally weighted MCI-positive Boolean profiles, not to a patient population.

**Labelled scenarios vs distinct networks.** The 35 edges give 70 labelled single stuck-at errors, but these
induce only **55 distinct network functions**: different stuck-at edges can produce the same next-state map
(fixing `waso` at 1 and fixing `sleeplivroom` at 1 in the MCI rule both reduce it to `!wsq3 & !compuse`).
The paper counts distinct networks. This leaves the strict criteria unchanged -- a repeated network is a
repeated constraint -- but it changes any count of *how many* scenarios a plan may fail in, and any
leave-one-out analysis, where deleting one label would otherwise leave an identical network in place.
The `_dedup` programs below produce the numbers reported in the paper; the originals are kept for comparison.

Everything is solved exactly by enumeration in C. A time-expanded MILP (Python, PuLP + HiGHS) solves the
same problem for networks too large to enumerate, and is validated against the enumeration.

## Repository layout

```
data/dinwoodie_life.bnet        the network (Dinwoodie 2016, Figure 4), BoolNet/.bnet format
c/mci_core.h                    network, intervention options and costs, sync and async classifiers
c/analysis.c                    main analysis: all criteria x comorbidity profiles, critical links, cost sensitivity
c/dedup_analysis.c              70 labelled scenarios -> 55 distinct networks; which labels collapse (Section 4.3)
c/tolerance_sweep.c             tolerance sweep counting labels; kept for comparison only
c/tolerance_sweep_dedup.c       tolerance sweep counting distinct networks -- Table 6 and Figure 3
c/critical_links.c              leave-one-out counting labels; kept for comparison only
c/critical_links_dedup.c        leave-one-out over distinct networks, both criteria -- Section 5.4
c/sleep_route.c                 Section 5.4 mechanism: the upstream errors that block the sleep route
c/cardinality_check.c           Section 4.5: cost-optimal cardinality equals minimum feasible cardinality
c/intervention_set.c            sensitivity to the set of allowed interventions
c/two_errors.c                  robustness to two simultaneous stuck-at errors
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
python/validate_milp_robust.py  MILP vs enumeration, model-robust criterion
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

This takes roughly an hour and a half on the two-core machine used for the paper; most of the time is the
robust MILP validation, followed by `c/two_errors.c`. Each program can also be run on its own; see the
comments in `run_all.sh` for which table or section each one produces.

Note: PuLP 2.9 is pinned because PuLP 3/4 changed the variable API.

## Main findings

* Nominal model: no patient needs more than one habit; mean cost 0.38.
* Combined robustness: 55% of profiles need two habits; mean cost 3.68.
* Comorbidities matter mainly once robustness is required (cost of arthritis + insomnia: 0.75 nominal, 7.18 combined).
* Personalisation saves 1.04 to 6.62 effort units per profile compared with the best one-size-fits-all plan.
* The need for a second habit traces to one uncertain link: the protective effect of fast walking (`wsq3`) on MCI.
  Excluding that one scenario restores a one-habit plan for 100% of the affected profiles under both robust
  criteria, and tolerating failure in a single distinct network removes every two-habit plan for profiles
  without comorbidity.
* Two simultaneous errors: the 2,451 labelled two-error scenarios induce 1,486 distinct networks. Exactly one
  of them defeats every plan for every profile, and it is reached by two labels; `c/two_errors.c` finds it and
  Proposition 2 of the paper proves it.

## References

* Dinwoodie, I. H. (2016). Computational methods for asynchronous basins. *Discrete and Continuous Dynamical Systems - Series B*, 21(10), 3391-3405. https://doi.org/10.3934/dcdsb.2016103

## Licence

MIT (see `LICENSE`).
