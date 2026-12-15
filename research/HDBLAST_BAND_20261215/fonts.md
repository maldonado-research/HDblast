# Reproducing the energy charts

[Study guide](README.md) · [Two-page brief](brief.pdf) · [Generator](brief.py)

The PDF embeds subsets of Liberation Sans Regular, Liberation Sans Bold and Liberation Serif Regular. Readers can open it without installing the fonts.

## Build from the displayed curves

Run the generator from this directory with Python, ReportLab and Liberation Fonts. The reference build used Python 3.12.14, ReportLab 4.4.9 and the Debian package `fonts-liberation` version `1:2.1.5-3`. The script looks in `/usr/share/fonts/truetype/liberation2/` and then `/usr/share/fonts/truetype/liberation/`. On systems with a separate `fonts-liberation2` package, use that package for version 2. Font or library changes can affect the PDF bytes.

~~~sh
python3 -I -B brief.py
~~~

By default, [brief.py](brief.py) reads the JSON inside the script element with ID `curves` in [the interactive study](../../site/band/index.html). It accepts a different HTML path or a JSON file as its only argument. It writes `brief.pdf` beside the generator. No network connection or browser is needed.

## Recompute the curves

[The numerical solver](curves.py) generates the same grid from the model with 96 environment sites. The reference calculation used NumPy 2.3.5 and SciPy 1.17.0. Run the following commands from the study directory in a shell with `mktemp`. The temporary directory keeps the intermediate JSON separate from the published files.

~~~sh
study="$PWD"
scratch=$(mktemp -d)
(cd "$scratch" && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B "$study/curves.py")
python3 -I -B brief.py "$scratch/data.json"
~~~

Each time index $i$ represents a separate square pulse of length $i/50$. The first chart uses $i=585$. The curves beneath it connect the 101 results for each band from $i=525$ through $625$. We selected these examples after exploring parameters. The connecting lines guide the eye. See the [study](README.md) for the scope of the mathematical bounds.

## Accounting conventions

For the figures, both donors are present, $\delta=1.5$ and their initial total energy is $4+2\delta=7$. In the data, $E,L,A,W$ are the mean daughter energy, donor loss, environment gain and work done on the cell, each divided by this total. To compare with outputs using divisor four, multiply those outputs by $4/7$. The letter $A$ in this equation denotes the gain of the environment. The spin setting is specified separately.

The generator checks $L=1.75 E$ and $E+A=L+W$ to within $3\times10^{-10}$ for every source row at this detuning. This allows for rounding each input fraction to ten decimal places. The stacked bars use

$$
100(1-L),\qquad 100E,\qquad 100A,\qquad -100W.
$$

The donor share is the energy left after the pulse. The controller's share is the energy it receives. All changes use scattering on minus scattering off before rounding to two decimals. This is why the two printed percentages for setting B in the lower band can give a difference one hundredth of a point above the printed change.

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
