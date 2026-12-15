# Reproducing the research brief

[Study guide](README.md) · [Two-page brief](brief.pdf) · [Generator](brief.py)

The PDF embeds subsets of Liberation Sans Regular, Liberation Sans Bold and Liberation Serif Regular. No system font installation is needed to read it.

To rebuild from this directory, use Python 3.12 with NumPy, SciPy, ReportLab 4.4.9 and Liberation Fonts 2.1.5. The reference run used Python 3.12.14 and the Debian package `fonts-liberation` version `1:2.1.5-3`. The script checks `/usr/share/fonts/truetype/liberation2/` and then `/usr/share/fonts/truetype/liberation/` for each file. On systems with the separate `fonts-liberation2` package, use that package for version 2. Font or library changes may affect the PDF bytes.

~~~sh
python3 -I -B brief.py
~~~

The generator uses NumPy and SciPy. The reference versions were 2.3.5 and 1.17.0. Keep [grid.py](../HDBLAST_TRANSFER_20261215/grid.py) in the neighboring study directory. The PDF generator calls its graph and measurement functions for grid B with daughter mass one. It computes the plotted values without reading a results file.

## Energy and label counts

Let $\delta_i$ be the change in the total particle energy from its initial value. Reservoir energy at particle configuration $i$ is $20-\delta_i$. The model assigns this energy to each of $D_i$ labels, where $D_i$ is the nearest integer to $n(1-\delta_i/20)^2$. The initial reservoir label is uniformly distributed over $1,\ldots,n$.

A matched transition of strength $h$ has rate

$$
 b=\int_0^\infty e^{-a}\sin^2(ha)\,da=\frac{2h^2}{1+4h^2}.
$$

This is the mean transition probability per attempt at unit attempt rate for an exponential distribution of pulse area. In the aligned model, label $k$ permits a transition from $i$ to $j$ only if $k\le\min(D_i,D_j)$. The generator groups all labels with identical allowed configurations. A fresh uniform matching on every attempt gives rate $b\min(1,D_j/D_i)$. Averaging over the starting label gives the same initial rates under both rules.

The printed differences compare scattering on with scattering off for each rule. They are expectations per system of two initial donors. Energy in the new particles includes the bosons and both the original and redirected fermion species. Values in the tables are rounded independently.

## Numerical checks

For a column generator $G$, use the stochastic matrix $P=I+G/2$. Its nonnegativity and column sums are checked for every layer. The auxiliary Poisson process has rate two. At each of 321 times spaced by $1/64$, the program evaluates the first 65 terms of

$$
 e^{tG}=e^{-2t}\sum_{k=0}^{\infty}\frac{(2t)^k}{k!}P^k.
$$

On $0\le t\le5$ the omitted Poisson mass is at most $e^{-10}10^{65}/[65!(1-10/66)]<10^{-28}$. This controls series truncation only. The floating-point checks cover the initial transition law, normalization, nonnegativity and the identity $\Delta E=\Delta L+\Delta W$. The plot joins samples. See [the matrix exponential check](independent.py) for another implementation.

The [crossing proof](crossing.md) and its [integer verification](crossing.py) establish the signs for all $n\ge16$. The shaded strip on the first page shows the common interval $3.75\le t\le4$. The actual times of the two crossings depend on the label count.

## Waiting time

The second figure plots the conditional rate $-S'(t)/S(t)$ of the **first** jump, where $S$ is the probability that no jump has occurred. With $p=d/n$ the two survival probabilities are

$$
 S_{\mathrm{aligned}}(t)=p e^{-5t/3}+(1-p)e^{-7t/6},\qquad
 S_{\mathrm{fresh}}(t)=e^{-[5p/3+7(1-p)/6]t}.
$$

For $n=16,64,400$ the fast label counts $d$ are $14,58,361$. The plot uses $n=400$. Its slow share at time $t$ among aligned runs still waiting is $(1-p)e^{-7t/6}/S_{\mathrm{aligned}}(t)$. Returning to the initial configuration after a jump does not count as still waiting.

## Embedded font attribution

[Liberation Fonts](https://github.com/liberationfonts) are distributed under the SIL Open Font License 1.1. The following font notices and license apply to the embedded fonts. The research content has its own [license](LICENSE).

~~~text
Digitized data copyright (c) 2010 Google Corporation with Reserved Font Arimo, Tinos and Cousine.
Copyright (c) 2012 Red Hat, Inc. with Reserved Font Name Liberation.

This Font Software is licensed under the SIL Open Font License,
Version 1.1.

This license is copied below, and is also available with a FAQ at:
http://scripts.sil.org/OFL

SIL OPEN FONT LICENSE Version 1.1 - 26 February 2007

PREAMBLE The goals of the Open Font License (OFL) are to stimulate
worldwide development of collaborative font projects, to support the font
creation efforts of academic and linguistic communities, and to provide
a free and open framework in which fonts may be shared and improved in
partnership with others.

The OFL allows the licensed fonts to be used, studied, modified and
redistributed freely as long as they are not sold by themselves.
The fonts, including any derivative works, can be bundled, embedded,
redistributed and/or sold with any software provided that any reserved
names are not used by derivative works.  The fonts and derivatives,
however, cannot be released under any other type of license.  The
requirement for fonts to remain under this license does not apply to
any document created using the fonts or their derivatives.



DEFINITIONS
"Font Software" refers to the set of files released by the Copyright
Holder(s) under this license and clearly marked as such.
This may include source files, build scripts and documentation.

"Reserved Font Name" refers to any names specified as such after the
copyright statement(s).

"Original Version" refers to the collection of Font Software components
as distributed by the Copyright Holder(s).

"Modified Version" refers to any derivative made by adding to, deleting,
or substituting — in part or in whole —
any of the components of the Original Version, by changing formats or
by porting the Font Software to a new environment.

"Author" refers to any designer, engineer, programmer, technical writer
or other person who contributed to the Font Software.


PERMISSION & CONDITIONS

Permission is hereby granted, free of charge, to any person obtaining a
copy of the Font Software, to use, study, copy, merge, embed, modify,
redistribute, and sell modified and unmodified copies of the Font
Software, subject to the following conditions:

1) Neither the Font Software nor any of its individual components, in
   Original or Modified Versions, may be sold by itself.

2) Original or Modified Versions of the Font Software may be bundled,
   redistributed and/or sold with any software, provided that each copy
   contains the above copyright notice and this license. These can be
   included either as stand-alone text files, human-readable headers or
   in the appropriate machine-readable metadata fields within text or
   binary files as long as those fields can be easily viewed by the user.

3) No Modified Version of the Font Software may use the Reserved Font
   Name(s) unless explicit written permission is granted by the
   corresponding Copyright Holder. This restriction only applies to the
   primary font name as presented to the users.

4) The name(s) of the Copyright Holder(s) or the Author(s) of the Font
   Software shall not be used to promote, endorse or advertise any
   Modified Version, except to acknowledge the contribution(s) of the
   Copyright Holder(s) and the Author(s) or with their explicit written
   permission.

5) The Font Software, modified or unmodified, in part or in whole, must
   be distributed entirely under this license, and must not be distributed
   under any other license. The requirement for fonts to remain under
   this license does not apply to any document created using the Font
   Software.



TERMINATION
This license becomes null and void if any of the above conditions are not met.



DISCLAIMER
THE FONT SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO ANY WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT
OF COPYRIGHT, PATENT, TRADEMARK, OR OTHER RIGHT.  IN NO EVENT SHALL THE
COPYRIGHT HOLDER BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,
INCLUDING ANY GENERAL, SPECIAL, INDIRECT, INCIDENTAL, OR CONSEQUENTIAL
DAMAGES, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
FROM, OUT OF THE USE OR INABILITY TO USE THE FONT SOFTWARE OR FROM OTHER
DEALINGS IN THE FONT SOFTWARE.
~~~
