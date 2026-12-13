# Authors: Pablo D. Dans, Fabiana Salazar and Marco Pasi
# Copyright (C) 2026 Dr Pablo D. Dans, DansLab, www.danslab.xyz
# SPDX-License-Identifier: MIT

"""Panmer: equal-length oligonucleotide libraries that cover every k-mer."""
__version__ = '1.0.0'

from .alphabet import DNA, RNA, Alphabet, custom, modxna, with_mods  # noqa: E402,F401
from .analyze import analyze  # noqa: E402,F401
from .design import design  # noqa: E402,F401
from .kmers import counts  # noqa: E402,F401
