// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form: "prose")
#show: manual.with(
  subtitle: "Exact periodic water waves in time-dependent conformal coordinates",
  opening: [
    A steep capillary trough pinches inward until a vertical line intersects the free surface three times. Any solver built on a single-valued graph $y = eta(x)$ fails at the vertical tangent, whereas a time-dependent conformal map tracks the smooth curve $(x(alpha, t), y(alpha, t))$ right up to self-contact without dividing by the horizontal slope.

    #drawing("cover_overturn", placement: none, width: 99%, caption: [An exact overhanging capillary wave of Crapper at $A = 0.43$ (steepness $H_w \/ lambda = 4 A \/ (pi (1 - A^2)) approx 0.671688$, with $L = 2 pi$ m, $sigma \/ rho = 1 "m"^3 \/ "s"^2$, and $g = 10^(-30) "m" \/ "s"^2$) mapped from the lower half-plane. Faint curves trace lines of constant conformal coordinates $(alpha, beta)$ inside the fluid, and shading displays the laboratory speed $|bold(u)|$ beneath the overhanging trough.]) <fig-cover_overturn>

    This manual develops the exact one-dimensional periodic Euler water-wave equations in time-dependent conformal coordinates across five unified formulations: flat-bed gravity, capillary–gravity, constant-vorticity, and forced-damped waves; static and moving variable bathymetry; deep-water polynomial Dyachenko variables; parametrically forced Faraday waves; and electrohydrodynamic conducting liquids under vertical electric fields. Starting from the conformal strip geometry in @sec-first, the text derives every conservation law, constructs certified interior velocity and forward pressure reconstruction, establishes matrix-free tangent, Parseval adjoint, and Taylor-jet operators across single through arbitrary floating-point precision, records verified corrections to earlier published conformal formulas, and closes with four worked decision-driven tutorials and the side-by-side model catalogue.
  ],
  guide: [
    #v(3mm)
    *Four starting points.* For a steep periodic wave or an overturning capillary crest, run the opening example in @sec-first and continue to @sec-overturning. For shoaling over submerged topography or wave generation by a moving seabed, start with @sec-bathymetry. For Faraday instability tongues or vertical electric fields, see @sec-dyachenko-faraday and @sec-ehd. To learn every physical and numerical check step by step, work through the four guided tutorials in @tutorials, or compare all ten model equations side by side in @models. The #link("https://waterwavelab.org/docs/ConformalWaterWaves/")[online pages] supply runnable examples for every exported name.

    *Install in Julia 1.10 or later.* Start Julia in any folder and run these lines once to register `WaterWaveRegistry` and install the library alongside `WaterWaveBase` and `WaveTimeSteppers` (used directly in the tutorials and examples):
    ```julia
    using Pkg
    Pkg.Registry.add("General")
    Pkg.Registry.add(Pkg.RegistrySpec(
        url = "https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
    Pkg.activate("conformal"; shared = true)
    Pkg.add(["ConformalWaterWaves", "WaterWaveBase", "WaveTimeSteppers"])
    ```

    *Scope.* Time-dependent conformal mapping requires a periodic one-dimensional horizontal cross-section; non-periodic bounded wave tanks are treated by boundary integral methods, and three-dimensional surfaces lie outside the complex-analytic strip framework.
  ],
)
#include "first.typ"
#include "flat.typ"
#include "overturning.typ"
#include "bathymetry.typ"
#include "dyachenko_faraday.typ"
#include "ehd.typ"
#include "kinematics.typ"
#include "operators.typ"
#include "tutorials.typ"
#pagebreak(weak: true)
#include "models.typ"
#include "errata.typ"
#pagebreak()
= Calls and sources <names>

#reference()

#bibliography("/refs.bib", style: "/WaterWaveDocs/references.csl")
