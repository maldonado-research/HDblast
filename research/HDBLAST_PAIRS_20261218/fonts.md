# Reproducing the mobile-pair brief

[Study](README.md) · [Brief](brief.pdf) · [Generator](brief.py)

The three-page PDF contains vector diagrams, embedded subsets of three Liberation fonts, headings, figure descriptions, links and tagged tables with row and column headers. Readers need no extra fonts.

## Build offline

Run this command from the study folder.

~~~sh
python3 -I -B brief.py
~~~

The script reads the eight files below and replaces `brief.pdf` beside the script. To read the CSV files from a different directory, supply its path as the sole argument. Keep Python assertions enabled for the data and layout checks.

| Case | Hopping J | Kinetic bandwidth per pair | Probabilities | Mean energies |
|---|---:|---:|---|---|
| 1D narrow | 0.08 | 0.32 | [both_packet2.csv](both_packet2.csv) | [both_packet_energy2.csv](both_packet_energy2.csv) |
| 3D narrow | 0.08 / 3 | 0.32 | [cubic_width_packet2.csv](cubic_width_packet2.csv) | [cubic_width_packet_energy2.csv](cubic_width_packet_energy2.csv) |
| 1D wide | 0.24 | 0.96 | [line_wide_packet2.csv](line_wide_packet2.csv) | [line_wide_packet_energy2.csv](line_wide_packet_energy2.csv) |
| 3D wide | 0.08 | 0.96 | [cubic_bond_packet2.csv](cubic_bond_packet2.csv) | [cubic_bond_packet_energy2.csv](cubic_bond_packet_energy2.csv) |

The reference build used Python 3.12.14, ReportLab 4.4.9 and Debian `fonts-liberation` version `1:2.1.5-3`. The generator looks in `/usr/share/fonts/truetype/liberation2/` and then `/usr/share/fonts/truetype/liberation/`. On distributions with a separate `fonts-liberation2` package, use that package for version 2. The build fixes the PDF metadata date and uses ReportLab’s invariant mode. Different fonts or libraries may affect layout or PDF bytes.

## Checking the figures

**Page 1.** Each row gives currents for reflected and transmitted sources. Within a chosen sample, add the relevant currents for neither donor converted, A alone, B alone and both. Divide each by the sum of all four to get probabilities $p_0$, $p_A$, $p_B$ and $p_{AB}$. The generator checks the total over both directions against one at each gap. The two markers show $10^6 p_{AB}$ and $10^6(p_A+p_{AB})(p_B+p_{AB})$. The ratio uses the unrounded probabilities. The conditional comparisons at contact repeat the normalization and product calculation separately for reflection and transmission.

**Page 2.** Each entry gives $100 p_{AB}$ as a percentage, including both directions. Each step between horizontal ticks represents a factor of ten. The two left markers compare the narrow bands and the two right markers compare the wide bands. The same hopping strength of 0.08 instead pairs the narrow half-line with the wide cubic lattice.

To check the comparison for reflected sources, the script repeats the conditional calculation from page 1 with the reflected currents at all four gaps in all four models. It verifies that the ratio is below one for both narrow bands and above one for both wide bands.

The localized state at the creation site has mean free kinetic energy $2J$ on the half-line and $6J$ on the cubic lattice. Subtracting this mean from the kinetic operator and applying it to the state gives amplitude $-J$ on each adjacent site. There is one neighbor at the half-line endpoint and six at the cubic origin, so the variances are $J^2$ and $6J^2$. The outgoing energy averages on page 3 also depend on the scattering amplitudes.

**Page 3.** Each mean includes all outcomes per incident source. For each row, `released` equals $0.125(p_A+p_B+2p_{AB})$ and `source_gain` equals `released` minus `kinetic_A` and `kinetic_B`. The generator checks both identities and the sign of the mean change. The upper bar at contact in the wide cubic case shows the donors’ release and the magnitude of the source’s loss. The lower bar shows the two pairs’ relative kinetic energies. Both bars use unrounded values to determine segment lengths.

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
