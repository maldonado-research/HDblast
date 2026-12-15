# Reproducing the research brief

[Study guide](README.md) · [Two-page brief](brief.pdf) · [Generator](brief.py)

The PDF embeds subsets of Liberation Sans Regular, Liberation Sans Bold and Liberation Serif Regular. No system font installation is needed to read it.

To rebuild from this directory, use Python 3.12, ReportLab 4.4.9 and Liberation Fonts 2.1.5. The reference run used Python 3.12.14 and the Debian package `fonts-liberation` version `1:2.1.5-3`. The script checks `/usr/share/fonts/truetype/liberation2/` and then `/usr/share/fonts/truetype/liberation/` for each file. On systems with the separate `fonts-liberation2` package, use that package for version 2. Font or library changes may affect the PDF bytes.

~~~sh
python3 -I -B brief.py
~~~

Both charts are calculated from the [resonant model](resonant.md) with equal conversion strengths. No input table is required.

* The first page samples 721 exposures from zero to $2\pi$. At every point the generator checks the energy fraction against direct evolution of the four amplitudes in steps of $\pi/360$, using a Taylor series through degree 14 for each step. The two computations agree within $10^{-12}$. The small-exposure series is checked separately through degree six with rational numbers for scattering strengths 0, 1, 2 and 3.
* The second page uses the rational formula for the limiting mean at 500 positive strengths in steps of 0.01 and checks it against the frequency decomposition. The open circle at 62.5% is the limit as positive scattering strength tends to zero. The filled circle at 50% is the actual result at zero. The peak occurs at $\ell=\sqrt{4\sqrt{10}-12}$. The curves join sampled points.
* The generator also evaluates the finite uniform average analytically at $X=20\pi$. For the joint limit it uses $u=\sqrt{2}\,\ell X$, equivalent to $\sqrt{2}\,\tau$ in the proof. It checks the convergence numerically at five choices of $u$ with $X=10^3,10^5,10^7$. At $u=3\pi/2$ the limiting mean is $5/8+1/(12\pi)$.

The percentages describe expected fractions of the initial energy after the pulse. The arithmetic checks are consistency tests. See the [derivation](resonant.md) for the limits, [independent matrix calculations](resonant.py) for numerical comparisons and the [momentum model](shell.md) for restrictions on the modes.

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
