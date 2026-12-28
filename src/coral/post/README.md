# CORAL: post/

Post-processing.

## Content

* `coral_results.h/.cpp`: reading CORAL's time series
* `coral_fatigue.h/.cpp`: the cycles of a series (`core/coral_cycles.h`), Miner's sum, damage-equivalent range; the damage of
  cables over several sea states (`sum_cable_damage`: the tables of `cable_fatigue` with the share of the time of each)
* `coral_extremes.h/.cpp`: peaks between mean upcrossings, block maxima, Gumbel fit with probability-weighted moments

`CORAL <results> post <channel>` prints extremes, equivalent range and fatigue life of the channels of a run.
`CORAL <table> fatigue <share> [<table> <share> ...]` prints the fatigue life of cables over several sea states.

## Planned content

* spectra
* wave energy: mean power, capture width, power matrices

## May include from

all physics folders, `io`
