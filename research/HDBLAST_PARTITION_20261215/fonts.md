# Reproducing the two-page energy partition brief

[Study](README.md) · [Brief](brief.pdf) · [Generator](brief.py) · [Means](ledger.csv) · [Beats](beats.csv)

The PDF contains vector figures, embedded subsets of three Liberation fonts, headings, figure descriptions, tagged tables with row and column headers, and links. Readers need no separate font installation.

## Build offline

From the study directory run

~~~sh
python3 -I -B brief.py
~~~

The generator reads `ledger.csv` and `beats.csv` beside it and replaces `brief.pdf` there. To load both CSV files from another directory, pass that directory as the sole argument. The reference build used Python 3.12.14, ReportLab 4.4.9 and Debian `fonts-liberation` version `1:2.1.5-3`. The generator tries `/usr/share/fonts/truetype/liberation2/` and then `/usr/share/fonts/truetype/liberation/`. On distributions with a separate `fonts-liberation2` package use that package for version 2. Changing the fonts or libraries may affect layout or PDF bytes.

## Reading the figures

The script checks probability and energy conservation in the two packet averages and the fixed-energy row for each setting. In the first figure, divide the contributions for the guided outcome by its probability $P$. Its mean incoming energy is the total input less the incident energy associated with the free outcomes, divided by $P$.

$$
E_{\rm guided} = \frac{5-T_{\rm free}+N_{\rm free}/8}{P}.
$$

This value rounds to 5.000 in the narrow A-off example. Conditioning can change the energy distribution. The localized kinetic energy is positive and is subtracted when calculating the amount left for the chain. In the table below the figure all contributions use the entire incident packet. The net kinetic gain is $T_{\rm free}+T_{\rm loc}-5$. Rounding is independent in each column.

The second page marks the two openings at $E=49/8+\beta$ using the reported mode energies. The line plot uses the six B-on coefficients for localized kinetic energy in the wider packet. For each row of [beats.csv](beats.csv) let $g$ be the gap, $a$ the entry in `T_re` and $b$ the entry in `T_im`. Add $a\cos(gt)+b\sin(gt)$ to the late-time mean. The stored coefficients already include both conjugate contributions. The plot shows this sum **without** the mean, multiplied by one million and evaluated every two model time units. The sum of $\sqrt{a^2+b^2}$ gives a conservative envelope for this finite sum. It need not be attained. It gives no bound on transient terms or numerical error.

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
