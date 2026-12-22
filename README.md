# Snowfake
Copyright © 2012 Bart Massey  
Rewrite by Claude Code 2026

This program grows Gravner–Griffeath "snowfakes": simulated
snow crystals, as described in

> Janko Gravner and David Griffeath, "Modeling Snow Crystal
> Growth II: A mesoscopic lattice map with plausible
> dynamics", Physica D: Nonlinear Phenomena (237)385–404
> 2008, URL http://psoup.math.wisc.edu/papers/h2l.pdf
> accessed 2012/12/17.

A copy of the paper is included as
`gravner-griffeath-snowfake.pdf`. It renders the results as
PNG or SVG, with each lattice cell drawn as a hexagon shaded
by its crystal mass, at sizes and resolutions suitable for
printing (Christmas cards, say).

## Building

    cargo build --release

The binary is `target/release/snowfake`.

## Usage

    snowfake                       # simple star -> snowfake.png
    snowfake --list                # presets and palettes
    snowfake -p stellar-dendrite --palette gold \
        --card 5x7 -o card.png     # 1500x2100 at 300 dpi
    snowfake -p fern -o fern.sfk -o fern.svg

Output type follows the file extension. `.sfk` saves the raw
crystal, so you can try other colors or sizes without growing
it again:

    snowfake --load fern.sfk --palette frost -o fern-print.png

The parameters that made each image are stored in a PNG text
chunk (`Comment`) or an SVG comment, so a favorite flake can
be reproduced.

### Presets

The presets come from the appendix of the paper; the figure
each one reproduces is shown by `--list`. Any parameter can
be overridden: `--rho`, `--beta`, `--alpha`, `--theta`,
`--kappa`, `--mu`, `--gamma`, `--sigma`. In addition,
`--drift` grows (or with a negative value, shrinks) the vapor
by a fixed proportion each step, and `--event STEP:FACTOR`
(or `STEP:FACTOR:KAPPA`) multiplies the vapor by `FACTOR` at
step `STEP`, optionally changing κ too. The paper uses both
to model a crystal drifting through a cloud.

Most presets finish in seconds. The slow plates
(`plate-ends`, `ribbed-plate`, `plate`) take a minute or two.

### Size and appearance

* `-r/--radius`: crystal radius in cells at which to stop.
  `--max-steps` caps the run time.
* `--domain`: radius of the simulated region (default twice
  the crystal radius). The vapor outside it is held at its
  ambient density.
* `--width`, `--height`, or `--card WxH` (inches) with
  `--dpi`: image size.
* `--palette`, or `--bg`, `--glow` and
  `--colors c1,c2,...` (least to most crystal mass) for
  custom colors.
* `--shading equalize` uses every shade equally, which brings
  out more internal detail; `--contrast` applies an exponent.
* `--rotate`: degrees; the default 30 points an arm up.
* `--sigma` with `--seed`: noise makes each flake unique.

## Implementation notes

The triangular lattice is stored on a square array, with
`(r, c)` adjacent to `(r±1, c)`, `(r, c±1)`, `(r+1, c+1)` and
`(r-1, c-1)`. The simulated region is a hexagon, so its edge
does not disturb the crystal's six-fold symmetry.

Masses are stored as 40-bit fixed-point integers. Integer sums
do not depend on the order of addition, so without noise the
six arms come out exactly identical; with floating point,
rounding differences get amplified by the attachment
thresholds and the arms drift apart.

The steps of each update follow the paper exactly. Diffusion
is double-buffered. Attachment decisions are all made from
the state before any cell attaches. Parallelism comes from
`rayon`.

## History

This started out in 2012 as a C program (still in the git
history) that never quite worked. The 2026 Claude Code Rust
rewrite fixes these problems with it:

* Only one of the two page buffers was initialized; the edge
  cells of the other were never written, so the simulation
  read uninitialized memory as vapor and attachment flags.

* Page flipping copied attachment and vapor into the new page
  but not boundary or crystal mass, so those came from two
  steps back and crystal mass was lost.

* Attachment updated neighbor counts in place during the
  sweep, so a cell could attach because of a neighbor that
  attached earlier in the same step. That breaks the
  simultaneous update and biases growth in scan order.

* Noise was switched on by γ rather than σ.

* The seed was placed one cell off center.

* Output was a cloud of circles with radius proportional to
  mass instead of hexagons.

## Sources and Acknowledgments

The 2026 rewrite was done entirely by Claude Code.

Gravner and Griffeath's own C code is available on their
website. Giles Hall and Rachael Holmes wrote an open-source
Python implementation, available on
[GitHub](https://github.com/vishnubob/snowflake).

## License

This work is available under the "MIT License". Please see
the file `LICENSE.txt` in this distribution for license terms.
