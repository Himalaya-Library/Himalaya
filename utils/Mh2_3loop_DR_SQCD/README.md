# 3-loop O(αt αs²) corrections to Mh² in the MSSM (archive)

These Mathematica files come from FlexibleSUSY (`meta/MSSM/`), where they were not used any more. They are kept here
for reference, unchanged.

| File | Contents |
|---|---|
| `Mh2_3loop_DR_SQCD_program.m` | Package `PoleMass` by A. Daniel Ochoa (RWTH Aachen, October 2017): calculation of the mass expansions of the Higgs boson pole mass in the MSSM |
| `Mh2_3loop_DR_SQCD.m` | Its result: the O(αt αs²) contribution to Mh² at O((v²/M_S²)⁰) in terms of MSSM DR-bar parameters (D. Ochoa, 18 October 2017) |
| `Mh2_3loop_DR_SQCD_to_cpp.m` | Script that writes the coefficients from `Mh2_3loop_DR_SQCD_program.m` as C++ functions in the namespace `himalaya::mh2_eft` (file `Mh2_EFT.cpp`) |

`Mh2_3loop_DR_SQCD_to_cpp.m` was run from the root of FlexibleSUSY: it loads `meta/TextFormatting.m` from
FlexibleSUSY and `meta/MSSM/Mh2_3loop_DR_SQCD_program.m`, so the paths in its `Get` calls must be adapted to run it
here. It contains an open TODO: the limit mU3 = mQ3 = m3 is not implemented.
