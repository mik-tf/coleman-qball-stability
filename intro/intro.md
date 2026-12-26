---
title: "When does a lump of field hold together? An introduction to Q-balls"
description: "A plain-language companion introduction to Certified Branch, Turning Point, and Vakhitov-Kolokolov Spectral Stability of Three-Dimensional Coleman Q-Balls."
author: "Michaël Perreault"
date: "2026-12-26"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "When does a lump of field hold together?"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** A Q-ball is a round lump of field that holds itself together because it carries a charge it cannot easily lose. Its field turns like the hand of a clock, and the speed of the turning sets the size of the lump. Slow turners are firm. Fast turners fall apart at a touch. This introduction explains where the border lies, why the least possible charge marks it, and how a computer can prove such a statement for infinitely many lumps at once. It accompanies the research paper *Certified Branch, Turning Point, and Vakhitov-Kolokolov Spectral Stability of Three-Dimensional Coleman Q-Balls*.

**Keywords.** Q-balls; solitons; stability; conserved charge; interval arithmetic; computer-assisted proof.

*Version 1.0.1, 2026-12-26. DOI: [10.5281/zenodo.25643732](https://doi.org/10.5281/zenodo.25643732). This text is licensed under CC BY 4.0.*

# A lump that turns {#sec.lump}

Drop ink into water and it spreads. Most lumps of field do the same: left alone, they flatten out and travel away as waves. A Q-ball does not.

Its field has an arrow at each point of space. Inside the lump all the arrows turn together, at one steady speed, like the hands of many clocks set to the same time. The turning carries a charge, and the total charge never changes. The field also attracts itself, up to a point. Between the turning and the attraction, the lump finds a shape that it can keep.

Friedberg, Lee and Sirlin studied such objects in 1976 [FLS76]. Sidney Coleman gave them their name in 1985 [Col85]. No Q-ball of this kind has been seen in nature. They are studied in theories of the early universe, and as one of the simplest examples of a particle-like object made from nothing but a field.

# One dial, two borders {#sec.dial}

Fix the law of the field. The round Q-balls without ripples then form a family with one dial, the turning speed $\omega$. At the slow end the ball is huge, with a flat inside and a thin wall, like a drop of liquid. At the fast end it is faint and wide, and hardly holds together.

![Charge of the Q-ball against its turning speed, for one choice of the law of the field (coupling 1).](fig_turning.png)

<!-- audio-description
A U-shaped curve of charge against turning speed. It starts very high on the left, falls to a lowest point marked with a black dot near speed 0.94, and rises steeply to the right. The left part, up to about 0.87, is green and labelled stable and cheaper than free particles. The short middle part, up to the dot, is blue and labelled stable but dearer than free particles. The part after the dot is orange and labelled unstable.
-->

Figure 1 shows the charge along the family. It comes down, reaches a lowest value and goes up again. Two speeds matter.

1. At the first border, near $0.872$, the ball costs exactly as much energy as the same charge carried by separate particles. Slower balls are cheaper than their pieces.
2. At the second border, near $0.941$, the charge is as small as it can be. Beyond it the balls are unstable.

Between the borders something curious happens. The ball costs more than its pieces, yet it holds. It is like a book standing on its edge: lying flat would take less energy, but a small nudge does not knock it over.

# Why the least charge is the tipping point {#sec.least}

Give a ball a small push. The charge cannot change, so the ball can only move among shapes with the same charge.

Every charge above the least one belongs to two balls, one on each side of the lowest point. Think of a landscape with a valley and a hilltop. The slow ball sits in the valley, the fast ball on the hilltop. A push in the valley makes the ball wobble. A push on the hilltop makes it roll away. When the charge is lowered, valley and hilltop move closer, and at the least charge they meet. Below it neither exists.

Vakhitov and Kolokolov found this rule in 1973, for beams of light [VK73]. It was made a theorem for a wide class of waves in the 1980s [GSS87]. The theorem has a condition, though. Someone has to show in which direction the charge really goes, along the whole family.

# What is new {#sec.new}

Numerical work has drawn curves like the one in Figure 1 for many years. But a drawing comes from a finite number of points. It cannot exclude a second small dip between two of them, and each dip would mean another change between firm and unstable.

The paper proves, for the standard law with a sixth-power term, that there is one dip and no other. It does so for every allowed strength of that term. For each strength there is one border where the energy balances, one border where the stability ends, and they always come in this order. For the case in Figure 1 the two borders are pinned down to about one part in a hundred million.

One idea makes this possible. The family seems to need two dials, the turning speed and the strength of the law. After a change of units, all these balls are copies of the balls on a single curve. One dial is enough. The second one enters only through a simple formula.

# How a computer can prove something {#sec.method}

A computer normally rounds, and rounded numbers prove nothing by themselves. The paper uses interval arithmetic. Each number is replaced by a pair, one too small and one too large, and each step rounds the first down and the second up. The truth stays trapped in between.

Infinitely many balls remain on the curve. So the curve is cut into 15672 short pieces, and each piece is treated as a whole. The program starts with a good guess for the ball and shows that a true one lies very close to it. Then it checks the slope of the charge, with every error counted.

Near the slow end the ball grows without limit, and no finite number of pieces would suffice. There the paper uses an argument on paper instead. A large ball is almost a drop of liquid with a sharp skin, and the skin decides how its charge grows.

# How far to trust it {#sec.trust}

The program was built in two different ways, and both gave the same output, letter for letter. A second program, written separately and with many more digits, solved the equations again and compared. It found no contradiction.

The limits matter as well. The result is about one kind of field and one standard law. It treats the field as a classical wave, without quantum effects. A stable ball stays close to its shape after a small push. The theorem does not say what happens after a large one.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Sidney Coleman, whose description of these lumps in *Q-balls*, Nucl. Phys. B **262** [Col85], led us to the family of solutions on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full statements, proofs, enclosures and the commands that repeat the computation are in the research paper *Certified Branch, Turning Point, and Vakhitov-Kolokolov Spectral Stability of Three-Dimensional Coleman Q-Balls*.

# References {#sec.references .unnumbered}

**[Col85]** S. Coleman, *Q-balls*, Nucl. Phys. B **262** (1985), 263-283, doi:10.1016/0550-3213(85)90286-x.

**[FLS76]** R. Friedberg, T. D. Lee and A. Sirlin, *Class of scalar-field soliton solutions in three space dimensions*, Phys. Rev. D **13** (1976), 2739-2761, doi:10.1103/PhysRevD.13.2739.

**[GSS87]** M. Grillakis, J. Shatah and W. Strauss, *Stability theory of solitary waves in the presence of symmetry, I*, J. Funct. Anal. **74** (1987), 160-197, doi:10.1016/0022-1236(87)90044-9.

**[VK73]** N. G. Vakhitov and A. A. Kolokolov, *Stationary solutions of the wave equation in a medium with nonlinearity saturation*, Radiophys. Quantum Electron. **16** (1973), 783-789, doi:10.1007/BF01031343.

