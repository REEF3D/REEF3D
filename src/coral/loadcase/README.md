# CORAL: loadcase/

Load cases and batch runs.

## Content

* `coral_ns9415.h/.cpp`: the load cases of a fish farm following NS 9415:2021 from one input of the farm and a site file:
  50-year waves and wind with 10-year current and the reverse per sector, the same with a broken line, the sea states of the wave
  climate for fatigue; utilisation and fatigue life per component, ropes as well as the
  stresses and the buckling of the collar's pipes, a report in Markdown. `CORAL <site file> ns9415 <folder> [evaluate]`

## Planned content

* IEC 61400-1 and 61400-3 design load cases: wind and wave conditions, seeds, events
* wave energy: sea-state matrices for power matrices

## May include from

all physics folders, `io`, `post`
