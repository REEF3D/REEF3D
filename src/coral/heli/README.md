# CORAL: heli/

A helicopter that lands on a deck that moves: rotor, landing gear, pilot. The ship is any body of the model, in REEF3D a
body of the resolved water (`fluid_body`, FNPF, NHFLOW or CFD): what the helicopter does to the deck goes into the ship's motion.

## Content

* `coral_heli_rotor.h/.cpp`: `heli_rotor`, the main rotor close above a deck: thrust by blade element theory with one dynamic
  induced velocity (Carpenter and Fridovich), solved with the step; ground effect by Hayden's fit for the part of the disc that is above
  the deck, less with wind across it; the air that a heaving deck pushes up; the jet: the momentum of the air as a pressure on
  the deck, a ring with its peak at 0.75 R, later than the thrust by the time the air takes, skewed by the wind, only where there
  is deck; controls with their lags, hub moment; in the air wake of the ship (`air_wake`, `wind/`) its mean over the disc and the tilt of the
  disc by its differences
* `coral_oleo.h/.cpp`: `oleo`, an oleo-pneumatic strut (polytropic gas, orifice, snubber, seal friction, stops). The tyre is a
  `contact` (`structure/`), the axle a body on a prismatic joint
* `coral_deck_pilot.h/.cpp`: `deck_pilot`: approach, hover over the spot, waiting for a quiet deck, descent, collective down when the wheels
  carry load; flies on the mean deck, not on its heave

Keywords: `io/coral_input_heli.h`. Unit test `Regression/unit/coral_heli_test.cpp`, regression case `fnpf_3d_coral_deck_landing` and `.._wake`, validation 80.

```
body heli mass 9780 inertia 9000 58000 55000 cog 0 0 12
body w_left mass 40 inertia 2 2 2 cog 1.35 1.38 10.33
joint j_left prismatic heli w_left point 1.35 1.38 10.33 axis 0 0 1
oleo o_left a heli 1.35 1.38 11.33 b w_left 1.35 1.38 10.33 F0 1.2e4 gas 0.322 stroke 0.3 C 2.2e4 C_rebound 6e4 friction 500
contact t_left a w_left 1.35 1.38 10.33 b ship plane 0 0 5 normal 0 0 1 size 22 12 along 1 0 0 radius 0.33 k 7e5 exponent 1.1 chi 0.15 mu 0.6
...
heli_rotor mr body heli hub 0 0 13.9 R 8.18 blades 4 chord 0.527 rpm 258 twist -16 mass 9900 hub_k 2.1e5 deck ship 0 0 5 size 22 12
deck_pilot pilot rotor mr foot 0 0 10 spot 0 0 5 wheels t_left t_right t_tail hover 5 sink 1 go 60 quiet 3 1.5 0.6 4 flat_pitch -2
```

Time step 0.005 s while the wheels touch.

## Not in it

* the air wake is one way: the rotor's jet does not change it, nor do the ship's motions unless they were in the flow computed;
  one direction of the wind relative to the ship per file; without `air_wake` the wind is that of `wind`, without the ship in it
* recirculation at a hangar wall, the fountain under the fuselage, the download on it, the vortex ring state
* moments of the rotor from uneven induced flow (a sloping deck, half a disc over the edge), blade flapping beyond a lag; of the wake's
  gusts only the mean and the gradients over the disc
* the jet beyond the edge of the deck: it does not press on the water
* the deck's own flexibility

## May include from

`core`, `structure`, `wind`
