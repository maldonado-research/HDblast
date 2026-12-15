# Reproducing the independent-chain brief

[Study](README.md) · [Brief](brief.pdf) · [Generator](brief.py) · [Probabilities](gaps.csv) · [Mode openings](levels.csv)

The PDF contains vector figures, embedded subsets of three Liberation fonts, headings, figure descriptions, tagged tables with row and column headers, and links. Readers need no separate font installation.

## Build offline

From the study directory run

~~~sh
python3 -I -B brief.py
~~~

The generator reads `gaps.csv` and `levels.csv` beside it and replaces `brief.pdf` there. To load both CSV files from another directory, pass that directory as the sole argument. The reference build used Python 3.12.14, ReportLab 4.4.9 and Debian `fonts-liberation` version `1:2.1.5-3`. The generator tries `/usr/share/fonts/truetype/liberation2/` and then `/usr/share/fonts/truetype/liberation/`. On distributions with a separate `fonts-liberation2` package use that package for version 2. Changing the fonts or libraries may affect layout or PDF bytes.

## Reading the figures

**Comparing the two models.** Each donor can release 0.125 units by converting. The packet has uniform probability density in incident energy from 4.999 to 5.001. A guided outcome leaves a wave on one chain. The exclusive two-chain probabilities add to $P_{\rm total}=P_A+P_B$. The script checks that sum at all 12 gaps and plots the ten with a shared-chain comparison. It leaves out 0.01 and 0.02 on the first page because the earlier study has no entry at either gap. See the [shared-chain estimates](../HDBLAST_SEPARATED_20261215/gaps.csv).

The first table gives the probabilities multiplied by one billion. The circle and square lie on a logarithmic horizontal scale, slightly offset vertically for visibility. The connecting line pairs results at the same gap. The ratio uses unrounded probabilities, $P_{\rm total}/P_{\rm shared}$. A value displayed as 1.000 can hide small differences.

**Which chain carries the wave?** The second table reports $100P_A/P_{\rm total}$ and $100P_B/P_{\rm total}$ as percentages at seven selected gaps. The bars give each chain’s share of guided outcomes. Their total length is fixed, even when the overall probability falls.

**Where a mode opens.** Each row in the last figure uses the sixth threshold in [levels.csv](levels.csv). Teal begins at the threshold energy and extends to 5.001. The three shown are the only sampled gaps with this threshold inside the packet. See [channel counts](channels.md) and the [numerical method](numerics.md). The [separate smaller-surplus calculation](switch.md) changes both the surplus and the incident energy window. Its conclusion does not follow from the plotted tables.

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
