# When do molten salts crystallize?

[Download the interactive page](https://github.com/qshao/molten-salt-design/raw/refs/heads/main/site/index.html). Open the saved HTML file in a browser with JavaScript enabled. The plot and illustration have no network dependencies. The links to the manuscript and code require access to the private repository.

## Five binary phase diagrams

Select LiCl–KCl, LiF–KF, NaCl–CsCl, NaF–CsF or NaF–RbF. Compare the published and symmetric entropy functions, toggle the literature readings, and expand the deviation table. Each liquidus runs from 1 to 99 mol% of the first salt, sampled every 0.5 percentage points with the exact eutectic inserted. The diamond denotes simultaneous saturation and the circle marks the equimolar liquidus. At NaF–CsF the curves coincide by construction. A missing uncertainty bar means no width was assigned.

[Tables 4 and 5](../paper/manuscript.pdf#page=33) and [Section S10](../paper/supporting.pdf#page=51) give the conditions and uncertainty conventions. The [generator](../tools/build_site.py) checks the saturation temperatures, primary crystals, deviation statistics and eutectic coordinates against the article results.

## LiCl–KCl at a fixed composition

The initial composition is 40 mol% LiCl. Use the slider, arrow keys or plot to choose a temperature. Switch between the initial driving force per mole of KCl and the amount of solid at equilibrium per 100 mol of feed. The shaded band is the experimental liquidus interval of the omitted sample. The illustration at the top shows LiF–KF schematically. It does not represent a simulated configuration.

## Rebuild the page

From the repository root, follow the [installation instructions](../README.md#reproduce-the-paper), then run

~~~bash
python tools/build_site.py
python tools/build_site.py --check
~~~

Edit [template.html](template.html) and rebuild [index.html](index.html). The [generator](../tools/build_site.py) uses the same [two liquid functions](../results/slope_pairs.json) as Figure 2. For each model it evaluates 161 temperatures in 0.1 K steps, computes the initial KCl chemical potential relative to the pure solid, and checks LiCl undersaturation. For positive KCl driving force it solves for the saturated liquid composition and uses the LiCl balance to calculate the solid fraction. Straight segments connect sampled values in the display. See the [thermodynamic calculation](../docs/THERMODYNAMICS.md) for the 830 K comparison.

The root README displays a linked screenshot of the opening section. GitHub renders the README as the repository overview. The HTML file runs locally after download.
