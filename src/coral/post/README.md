# CORAL: post/

Post-processing.

## Content

* `coral_results.h/.cpp`: reading CORAL's time series
* `coral_fatigue.h/.cpp`: rainflow counting (ASTM E1049), S-N curves (with those of DNV-OS-E301 for chain, wire and
  polyester rope), Miner's sum, damage-equivalent range
* `coral_extremes.h/.cpp`: peaks between mean upcrossings, block maxima, Gumbel fit with probability-weighted moments

`CORAL <results> post <channel>` prints extremes, equivalent range and fatigue life of the channels of a run.

## Planned content

* spectra
* wave energy: mean power, capture width, power matrices

## May include from

all physics folders, `io`
