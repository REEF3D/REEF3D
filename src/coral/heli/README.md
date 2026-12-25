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
* `coral_heli_blades.h/.cpp`: the blades of that rotor, each by itself (`flap_hinge`, `flap_inertia`): rigid blades that flap on hinges off the
  shaft, blade elements through the wind and the eddies of the wake, dynamic inflow of Pitt and Peters, forces and moments on the hub from the
  air and the blades' inertia; cyclic pitch for the tilt that the pilot asks for
* `coral_oleo.h/.cpp`: `oleo`, an oleo-pneumatic strut (polytropic gas, orifice, snubber, seal friction, stops). The tyre is a
  `contact` (`structure/`), the axle a body on a prismatic joint
* `coral_deck_pilot.h/.cpp`: `deck_pilot`: approach, hover over the spot, waiting for a quiet deck, descent, collective down when the wheels
  carry load; flies on the mean deck, not on its heave; with `level 1` he goes on holding the fuselage level with the deck by the stick until the
  wheels carry the weight (recommended on a deck that rolls: with the stick to neutral a helicopter can roll over)

Keywords: `io/coral_input_heli.h`. Unit test `Regression/unit/coral_heli_test.cpp`, regression case `fnpf_3d_coral_deck_landing`, `.._wake` and `.._blades`, validation 80.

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

With blades: `flap_hinge 0.381 flap_inertia 2050 flap_moment 386 blade_mass 116` in place of `hub_k`.

Time step 0.005 s while the wheels touch, and for the blades at 258 rpm.

## Not in it

* the air wake is one way: the rotor's jet does not change it, nor do the ship's motions unless they were in the flow computed;
  one direction of the wind relative to the ship per file; without `air_wake` the wind is that of `wind`, without the ship in it
* recirculation at a hangar wall, the fountain under the fuselage, the download on it, the vortex ring state
* moments of the rotor from uneven induced flow (a sloping deck, half a disc over the edge), blade flapping beyond a lag; without blades (`flap_hinge`) of the
  wake's gusts only the mean and the gradients over the disc
* with blades: lagging and torsion of the blades, their elasticity (vibration, blade loads), unsteady section forces; the inflow is
  linear over the disc (a rotor in a wind tunnel flaps 2.3 deg sideways at an advance ratio of 0.08, measured 3.4); change of the rotor speed
* the jet beyond the edge of the deck: it does not press on the water
* the deck's own flexibility

## May include from

`core`, `structure`, `wind`
