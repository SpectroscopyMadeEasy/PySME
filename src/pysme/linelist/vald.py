# -*- coding: utf-8 -*-
"""
Module for handling linelist data from the VALD3 database (http://vald.astro.uu.se/).


"""
import logging
import re
from io import StringIO
from os.path import dirname, join, exists
from copy import deepcopy

import numpy as np
import pandas as pd
import pybtex.database
from astropy import units as u

from ..abund import Abund
from ..isotopes.basis import DECLARATION, annotate, declaration
from .linelist import LineList, LineListError

logger = logging.getLogger(__name__)


def _bibliography(lines):
    entries = {}
    for line in lines:
        match = re.match(r"\s*(\d+)\.\s*(.*)", line)
        if match:
            entries[int(match[1])] = match[2].strip()
    return entries


class ValdError(LineListError):
    """Vald Data File Error"""


class ValdFile(LineList):
    """Atomic data for a list of spectral lines."""

    citation_info = r"""
    @ARTICLE{2015PhyS...90e4005R,
        author = {{Ryabchikova}, T. and {Piskunov}, N. and {Kurucz}, R.~L. and
        {Stempels}, H.~C. and {Heiter}, U. and {Pakhomov}, Yu and
        {Barklem}, P.~S.},
        title = "{A major upgrade of the VALD database}",
        journal = {Physica Scripta},
        year = "2015",
        month = "May",
        volume = {90},
        number = {5},
        eid = {054005},
        pages = {054005},
        doi = {10.1088/0031-8949/90/5/054005},
        adsurl = {https://ui.adsabs.harvard.edu/abs/2015PhyS...90e4005R},
        adsnote = {Provided by the SAO/NASA Astrophysics Data System}
    }
    @ARTICLE{2000BaltA...9..590K,
        author = {{Kupka}, F.~G. and {Ryabchikova}, T.~A. and {Piskunov}, N.~E. and
        {Stempels}, H.~C. and {Weiss}, W.~W.},
        title = "{VALD-2 -- The New Vienna Atomic Line Database}",
        journal = {Baltic Astronomy},
        keywords = {ATOMIC DATA, METHODS: SPECTROSCOPIC, STARS: ABUNDANCES, STARS: CHEMICALLY PECULIAR},
        year = "2000",
        month = "Jan",
        volume = {9},
        pages = {590-594},
        doi = {10.1515/astro-2000-0420},
        adsurl = {https://ui.adsabs.harvard.edu/abs/2000BaltA...9..590K},
        adsnote = {Provided by the SAO/NASA Astrophysics Data System}
    }
    @ARTICLE{1999A&AS..138..119K,
        author = {{Kupka}, F. and {Piskunov}, N. and {Ryabchikova}, T.~A. and
        {Stempels}, H.~C. and {Weiss}, W.~W.},
        title = "{VALD-2: Progress of the Vienna Atomic Line Data Base}",
        journal = {\aaps},
        keywords = {ATOMIC DATA, TECHNIQUES: SPECTROSCOPIC, SUN: ABUNDANCES, STARS: ABUNDANCES, STARS: ATMOSPHERES, STARS: CHEMICALLY PECULIAR},
        year = "1999",
        month = "Jul",
        volume = {138},
        pages = {119-133},
        doi = {10.1051/aas:1999267},
        adsurl = {https://ui.adsabs.harvard.edu/abs/1999A&AS..138..119K},
        adsnote = {Provided by the SAO/NASA Astrophysics Data System}
    }
    @ARTICLE{1997BaltA...6..244R,
        author = {{Ryabchikova}, T.~A. and {Piskunov}, N.~E. and {Kupka}, F. and
        {Weiss}, W.~W.},
        title = "{The Vienna Atomic Line Database : Present State and Future Development}",
        journal = {Baltic Astronomy},
        keywords = {DATABASES:  ATOMIC LINE PARAMETERS, STELLAR SPECTROSCOPY},
        year = "1997",
        month = "Mar",
        volume = {6},
        pages = {244-247},
        doi = {10.1515/astro-1997-0216},
        adsurl = {https://ui.adsabs.harvard.edu/abs/1997BaltA...6..244R},
        adsnote = {Provided by the SAO/NASA Astrophysics Data System}
    }
    @ARTICLE{1995A&AS..112..525P,
        author = {{Piskunov}, N.~E. and {Kupka}, F. and {Ryabchikova}, T.~A. and
        {Weiss}, W.~W. and {Jeffery}, C.~S.},
        title = "{VALD: The Vienna Atomic Line Data Base.}",
        journal = {\aaps},
        keywords = {ATOMIC DATA, STARS: ABUNDANCES, ASTRONOMICAL DATA BASES: MISCELLANEOUS},
        year = "1995",
        month = "Sep",
        volume = {112},
        pages = {525},
        adsurl = {https://ui.adsabs.harvard.edu/abs/1995A&AS..112..525P},
        adsnote = {Provided by the SAO/NASA Astrophysics Data System}
    }
    """

    acknowledgement = (
        r"This work has made use of the VALD database, operated at Uppsala University,"
        r"the Institute of Astronomy RAS in Moscow, and the University of Vienna."
    )

    def __init__(self, filename, medium=None, *, reference_fractions=None):
        self.filename = filename
        self.atmo = None
        self.abund = None
        self.unit = None
        self.energy_unit = None
        self.reference_fractions = reference_fractions
        linelist = self.loads(filename)

        super().__init__(
            linelist,
            lineformat=self.lineformat,
            medium=self.medium,
            citation_info=self.citation_info,
        )
        # Convert to desired medium
        if medium is not None:
            self.medium = medium

    @staticmethod
    def load(filename, *, reference_fractions=None):
        """
        Read line data file from the VALD extract stellar service

        Parameters
        ----------
        filename : str
            Name of the VALD linelist file to read

        Returns
        -------
        vald : ValdFile
            Parsed vald file
        """
        return ValdFile(filename, reference_fractions=reference_fractions)


    def __getitem__(self, index):
        if isinstance(index, str) and hasattr(self, index):
            return getattr(self, index)
        if isinstance(index, str) or (isinstance(index, list) and index and isinstance(index[0], str)):
            values = self._lines[index].values
            if index in self.string_columns:
                values = values.astype(str)
            return values

        if isinstance(index, (int, np.integer)):
            index = [index]
        return_list = deepcopy(self)
        return_list._lines = self._lines.iloc[index].copy()
        return_list.nlines = len(return_list._lines)
        return return_list

    def identify_valdtype(self, lines):
        """Determines whether the file was created with extract_all, extract_stellar, or extract_element
        and whether it is in long or short format

        Parameters
        ----------
        lines : list(str)
            file contents
        """
        header = lines[0].strip().split()

        if header[0] == "Damping":
            # short format extract all / extract element
            return "extract_all", "short"
        elif header[0] == "Lande":
            # long format extract all / extract element
            return "extract_all", "long"
        else:
            header = lines[1].strip().split()
            if header[0] == "Damping":
                # short format, extract stellar
                return "extract_stellar", "short"
            elif header[0] == "Lande":
                # long format, extract stellar
                return "extract_stellar", "long"

        raise ValueError("Could not identify ValdFile type")

    @staticmethod
    def _read_head(file):
        """Read the structural header, retaining declarations interleaved with it."""
        header, notes = [], []
        while True:
            pos = file.tell()
            line = file.readline()
            if not line:
                break
            if line.lstrip().startswith("WARNING") or DECLARATION.match(line):
                notes.append(line)
            elif header and "WL_" in header[-1]:
                file.seek(pos)
                break
            else:
                header.append(line)
                if len(header) > 3:
                    raise ValdError("VALD column header missing")
        return header, notes

    def loads(self, filename):
        logger.info("Loading VALD file %s", filename)

        # Long extract-stellar files declare their record count in the first
        # line.  They are by far the largest common VALD files, so avoid the
        # legacy readlines -> slices -> giant joined string path for this
        # unambiguous format.  Other variants retain the established parser.
        with open(filename, "r") as file:
            header, _ = self._read_head(file)
        if len(header) >= 2:
            valdtype, fmt = self.identify_valdtype(header)
            if valdtype == "extract_stellar" and fmt == "long":
                return self._loads_long_extract_stellar_stream(filename)

        return self._loads_legacy(filename)

    def _loads_legacy(self, filename):
        """Read formats without a safe streaming fast path."""

        with open(filename, "r") as file:
            header, preamble = self._read_head(file)
            lines = header + file.readlines()

        # Determine File type and format
        valdtype, fmt = self.identify_valdtype(lines)
        self.valdtype = valdtype
        preamble.extend(header)

        # Determine the number of lines in the file
        if valdtype == "extract_stellar":
            n = self.parse_header(lines[0])
            # Skip the info header if extract stellar
            self.header = lines[0]
            lines = lines[1:]
        else:
            self.header = ''
            n = self.parse_nlines(lines, fmt, valdtype)

        # Determine the units and medium in the linelist
        self.parse_columns(lines[1])

        # Split the lines into the different parts
        try:
            if fmt == "long":
                linedata = lines[2 : 2 + n * 4]
                refdata = linedata[3::4]
                self._ref_record = lines[2 + n * 4:]
                if valdtype == "extract_stellar":
                    atmodata = lines[2 + n * 4]
                    abunddata, self._ref_record = self._split_abund(lines[3 + n * 4:])
            elif fmt == "short":
                linedata = lines[2 : 2 + n]
                refdata = linedata
                self._ref_record = lines[2 + n:]
                if valdtype == "extract_stellar":
                    atmodata = lines[2 + n]
                    abunddata, self._ref_record = self._split_abund(lines[3 + n:])
        except IndexError:
            msg = "Linelist file is shorter than it should be according to the number of lines. Is it incomplete?"
            logger.error(msg)
            raise IOError(msg)

        # Process the individual parts
        linelist = self.parse_linedata(linedata, fmt=fmt, valdtype=valdtype)
        if valdtype == "extract_stellar":
            self.atmo = self.parse_valdatmo(atmodata)
            self.abund = self.parse_abund(abunddata)

        linelist['nlte_flag'] = np.nan

        self.citation_info += self.parse_references(refdata, fmt)

        return self._annotate(linelist, preamble, filename)

    @staticmethod
    def _split_abund(tail):
        end = next((i + 1 for i, line in enumerate(tail) if "'END'" in line), len(tail))
        return tail[:end], tail[end:]

    def _annotate(self, frame, preamble, filename):
        for line in preamble:
            if line.lstrip().startswith("WARNING"):
                logger.warning("VALD %s", line.strip())
        declarations = [line.rstrip("\r\n") for line in preamble if DECLARATION.search(line)]
        declarations.extend(line.rstrip("\r\n") for line in self._ref_record if DECLARATION.match(line))
        state = declaration(declarations)
        frame["isotope_declaration_text"] = "\n".join(declarations)
        frame["isotope_layout"] = f"{self.valdtype}/{self.lineformat}"
        self._source_footers = {str(filename): self._ref_record}
        self._isotope_declaration = state
        return annotate(frame, state, filename, getattr(self, "reference_fractions", None),
                        _bibliography(self._ref_record))

    def _loads_long_extract_stellar_stream(self, filename, chunk_size=20_000):
        """Read a counted long extract-stellar file with bounded text memory."""

        chunks = []
        reference_keys = set()
        with open(filename, "r") as file:
            headings, preamble = self._read_head(file)
            header, _, column_header = headings
            preamble.extend(headings)
            n = self.parse_header(header)
            self.header = header
            self.valdtype = "extract_stellar"
            self.parse_columns(column_header)
            input_unit = self.unit

            records = []
            for index in range(n):
                record = [file.readline() for _ in range(4)]
                if any(line == "" for line in record):
                    msg = (
                        "Linelist file is shorter than it should be according "
                        "to the number of lines. Is it incomplete?"
                    )
                    logger.error(msg)
                    raise IOError(msg)
                records.extend(record)

                if len(records) == 4 * chunk_size or index == n - 1:
                    reference_keys.update(
                        self._extract_reference_keys(records[3::4], "long")
                    )
                    # parse_linedata records the output unit on self; restore
                    # the input unit before parsing each independent chunk.
                    self.unit = input_unit
                    chunks.append(
                        self.parse_linedata(
                            records, fmt="long", valdtype="extract_stellar"
                        )
                    )
                    records = []

            atmodata = file.readline()
            abunddata = []
            for _ in range(18):
                line = file.readline()
                if line == "":
                    break
                abunddata.append(line)
                if "'END'" in line:
                    break
            if atmodata == "" or not abunddata:
                msg = (
                    "Linelist file is shorter than it should be according "
                    "to the number of lines. Is it incomplete?"
                )
                logger.error(msg)
                raise IOError(msg)
            self._ref_record = file.readlines()

        linelist = (pd.concat(chunks, ignore_index=True, copy=False) if chunks else
                    self.parse_linedata([], fmt="long", valdtype="extract_stellar"))
        self.atmo = self.parse_valdatmo(atmodata)
        self.abund = self.parse_abund(abunddata)
        linelist["nlte_flag"] = np.nan
        self.citation_info += self._format_references(reference_keys)
        return self._annotate(linelist, preamble, filename)

    def parse_nlines(self, lines, fmt, valdtype):
        if valdtype == "extract_stellar":
            pattern = r"^ '\S+',$"
        else:
            pattern = r"^\s*References\s*:?"
        pattern = re.compile(pattern, re.I)
        n = len(lines) - 2
        for i in range(2, len(lines)):
            if pattern.match(lines[i]) or DECLARATION.match(lines[i]):
                # Offset by the two header lines
                n = i - 2
                break

        if fmt == "long":
            n //= 4
        self.nlines = n
        return self.nlines

    def parse_header(self, line):
        """
        Parse header line from a VALD line data file
        and sets the internal parameters

        Parameters
        ----------
        line : str
            header line of a vald file

        Raises
        ------
        ValdError
            If the header is not understood
        """
        # Some VALD-compatible producers omit the comma between Vmicro and
        # the descriptive labels, e.g. ``2.0 Wavelength region``.  Split
        # only the numeric header fields and accept either spelling.
        words = [w.strip() for w in line.split(",", maxsplit=5)]
        # if len(words) < 5 or words[5] != "Wavelength region":
        #     raise ValdError(f"{self.filename} is not a VALD line data file")
        try:
            self._wavelo = float(words[0])
            self._wavehi = float(words[1])
            self.nlines = int(words[2])
            self._nlines_proc = int(words[3])
            vmicro = re.match(
                r"^([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\b",
                words[4],
            )
            if vmicro is None:
                raise ValueError
            self._vmicro = float(vmicro.group(1))
        except:
            raise ValdError(f"{self.filename} is not a VALD line data file")
        return self.nlines

    def parse_columns(self, line):
        match = re.search(r"WL_(air|vac)\((.*?)\)", line)
        medium = match.group(1)
        unit = match.group(2)

        match = re.search(r"(?:E_low|Ex(?:cit)?)\((.*?)\)", line)
        if match is None:
            raise ValdError(f"Could not identify excitation units in {line.strip()}")
        energy_unit = match.group(1)

        if medium == "air":
            self._medium = "air"
        elif medium == "vac":
            self._medium = "vac"
        else:
            raise ValueError(
                "Could not determine the medium that the wavelength is based on (air or vacuum)"
            )

        if unit == "A":
            self.unit = u.AA
        elif unit == "nm":
            self.unit = u.nm
        elif unit == "cm^-1":
            self.unit = u.cm**-1
        else:
            raise ValueError("Could not determine the unit of the wavelength")

        if energy_unit == "eV":
            self.energy_unit = u.eV
        elif energy_unit == "cm^-1":
            self.energy_unit = 1 / u.cm
        else:
            raise ValueError("could not determine the unit of the energy levels")

        return self.medium, self.unit, self.energy_unit

    def parse_linedata(self, lines, fmt="short", valdtype="extract_stellar"):
        """Parse line data from a VALD line data file

        Parameters
        ----------
        lines : list of str
            lines of the input data file
        fmt : {"short", "long"}, optional
            linelist format, short format has one
            line of data per spectral line, while the
            long format uses four lines per spectral line.
            The default is "short"

        Returns
        -------
        linelist : LineList
            the parsed linelist
        """

        if fmt == "short":
            if valdtype == "extract_all":
                names = [
                    "species",
                    "wlcent",
                    "excit",
                    "gflog",
                    "gamrad",
                    "gamqst",
                    "gamvw",
                    "lande",
                    "reference",
                ]
            if valdtype == "extract_stellar":
                names = [
                "species",
                "wlcent",
                "excit",
                "vmic",
                "gflog",
                "gamrad",
                "gamqst",
                "gamvw",
                "lande",
                "depth",
                "reference",
            ]

        elif fmt == "long":
            names = [
                "species",
                "wlcent",
                "gflog",
                "excit",
                "j_lo",
                "e_upp",
                "j_up",
                "lande_lower",
                "lande_upper",
                "lande",
                "gamrad",
                "gamqst",
                "gamvw",
            ]
            if valdtype == "extract_stellar":
                names += ["depth"]

            term_lower = lines[1::4]
            term_upper = lines[2::4]
            comment = lines[3::4]
            lines = lines[::4]

        data = StringIO("".join(lines))
        linelist = pd.read_csv(
            data,
            sep=",",
            names=names,
            header=None,
            quotechar="'",
            skipinitialspace=True,
            usecols=range(len(names)),
        )

        # Convert from cm^-1 to eV
        if self.energy_unit == 1 / u.cm:
            conversion_factor = 8065.544
            linelist["excit"] /= conversion_factor
            if fmt == "long":
                linelist["e_upp"] /= conversion_factor

        if fmt == "long" and len(linelist):
            comment = [c.replace("'", "").strip() for c in comment]
            linelist["reference"] = comment

            # Parse energy level terms
            # Extract Stellar has quotation marks around the levels
            # extract element does not...
            if valdtype == "extract_stellar":
                couple_lower = [t[1:8].strip() for t in term_lower]
                term_lower = [t.strip()[8:-1].strip() for t in term_lower]
                couple_upper = [t[1:8].strip() for t in term_upper]
                term_upper = [t.strip()[8:-1].strip() for t in term_upper]
            else:
                couple_lower = [t[:8].strip() for t in term_lower]
                term_lower = [t.strip()[8:].strip() for t in term_lower]
                couple_upper = [t[:8].strip() for t in term_upper]
                term_upper = [t.strip()[8:].strip() for t in term_upper]
            couple_lower = [ele  if ele != '' else '  ' for ele in couple_lower]
            couple_upper = [ele  if ele != '' else '  ' for ele in couple_upper]

            term_lower = np.char.partition(term_lower, " ")[:, (0, 2)]
            term_lower = np.char.strip(term_lower)
            idx = term_lower[:, 1] == ""
            term_lower[idx, 1] = term_lower[idx, 0]
            term_lower = np.char.add(
                np.char.add(term_lower[:, 0], " "), term_lower[:, 1]
            )

            term_upper = np.char.partition(term_upper, " ")[:, (0, 2)]
            term_upper = np.char.strip(term_upper)
            idx = term_upper[:, 1] == ""
            term_upper[idx, 1] = term_upper[idx, 0]
            term_upper = np.char.add(
                np.char.add(term_upper[:, 0], " "), term_upper[:, 1]
            )

            linelist["couple_lower"] = couple_lower
            linelist["term_lower"] = term_lower
            linelist["couple_upper"] = couple_upper
            linelist["term_upper"] = term_upper

            # extract error data
            error = np.array([s[:10].strip() for s in comment])
            error = LineList.parse_line_error(
                error,
                linelist["depth"] if valdtype == "extract_stellar" else None,
            )
            linelist["error"] = error

        # Convert from whatever unit to Angstrom
        if self.unit.is_equivalent(1 / u.cm):
            linelist["wlcent"] = (linelist["wlcent"].to_numpy() * self.unit).to_value(
                u.AA, equivalencies=u.spectral())
        else:
            linelist["wlcent"] *= self.unit.to(u.AA)
        self.unit = "Angstrom"
        self.lineformat = fmt

        return linelist

    def parse_valdatmo(self, line):
        """Parse VALD model atmosphere line from a VALD line data file

        Parameters
        ----------
        line : str
            line form the model atmosphere

        Returns
        -------
        atmo : str
            Name of the model atmosphere

        Raises
        ------
        ValdError
            If the line is not from a model atmosphere
        """
        lstr = line.strip()
        if lstr[0] != "'" or lstr[-2:] != "',":
            raise ValdError(f"error parsing model atmosphere: {lstr}")
        return lstr[1:-2]

    def parse_abund(self, lines):
        """Parse VALD abundance lines from a VALD line data file

        Parameters
        ----------
        lines : list of str
            Lines containing the VALD abundance data

        Returns
        -------
        abund : Abund
            Parsed abundance data

        Raises
        ------
        ValdError
            If the data could not be parsed
        """
        abstr = "".join(["".join(line.split()) for line in lines])
        words = [w[1:-1] for w in abstr.split(",")]
        if len(words) != 100 or words[99] != "END":
            raise ValdError(f"Error parsing abundances: {abstr}")
        pattern = [w.split(":") for w in words[:-1]]
        pattern = {el: float(ab) for el, ab in pattern}
        monh = 0
        return Abund(monh, pattern, type="sme")

    def parse_references(self, lines, fmt):
        references = self._extract_reference_keys(lines, fmt)
        return self._format_references(references)

    @staticmethod
    def _reference_patterns(fmt):
        # A reference string holds entries made of a source number, an
        # optional tag and a bibliography key, e.g:
        # 1 wl:K14   1 gf:K14   1 K14   6 BA-J
        # The column where it starts depends on the output (e.g. on the
        # energy unit), so look for the first tagged entry and read the
        # entries that directly follow it. The description before them and
        # the comment after them are not searched.
        if fmt == "long":
            idiscard = 45
        elif fmt == "short":
            idiscard = 90
        else:
            raise ValueError

        # A hyphen only counts between two key characters
        key = r"[\w+]+(?:-[\w+]+)*"
        # One entry may list several keys, e.g. "gf:BWL,BK" or "wl:LBT,iso:K08"
        more = rf"(?:,(?:\w+:)?{key})*"
        value = rf"(?:\w+:)?{key}{more}"
        end = r"(?=[\s']|$)"
        # The first entry is tagged "wl:" or "iso:". If it has no tag, the
        # first tag is "gf:", with the wavelength entry (and in short format
        # also the excitation entry) in front of it. Only there are untagged
        # entries accepted, so that e.g. "Lu 2 Bell" in a description is not
        # read as one. Their keys must contain a letter.
        n_untagged = 1 if fmt == "long" else 2
        untagged_key = rf"(?=[\d+-]*[^\W\d]){key}"
        first = (
            rf"(?:\d+\s+(?:wl|iso):"
            rf"|(?:\d+\s+{untagged_key}\s+){{0,{n_untagged}}}\d+\s+gf:)"
        )
        block = re.compile(
            rf"(?<![^\s']){first}{key}{more}{end}(?:\s+\d+\s+{value}{end})*"
        )
        entry = re.compile(rf"\d+\s+({value}){end}")
        # For strings without any tagged entry, search behind a fixed column
        fallback = re.compile(rf"\s\d+ (?:\w+:)?({key})(?=[\s'])")
        return block, entry, fallback, idiscard

    @staticmethod
    def _extract_reference_keys(lines, fmt):
        block, entry, fallback, idiscard = ValdFile._reference_patterns(fmt)
        references = set()
        blocks = set()
        for line in lines:
            match = block.search(line)
            if match is not None:
                # Many lines share the same entries, so parse each set once
                blocks.add(match.group())
            else:
                references.update(fallback.findall("\n" + line[idiscard:]))
        for text in blocks:
            for item in entry.findall(text):
                # Drop the tags, e.g. "LBT,iso:K08" gives "LBT" and "K08"
                references.update(k.rsplit(":", 1)[-1] for k in item.split(","))
        # We only need each reference ones
        return references

    @staticmethod
    def _format_references(ref):
        # Multiple references are seperated by '+'
        references = []
        for r in ref:
            references += r.split("+")
        # And make it unique again, if necessary
        references = set(references)
        # some data entries are case sensitive, but bibtex is case insnsitive
        # so remove those and replace them with fixed versions
        if "LWb" in references:
            references.add("LWb2")
            references.remove("LWb")
        if "LGb" in references:
            references.add("LGb2")
            references.remove("LGb")

        # Get references from bibtex file
        # TODO: only load this once? But then again, how often will we do this?
        bibdata = pybtex.database.parse_file(join(dirname(__file__), "VALD3_ref.bib"))
        # DEBUG:
        # pybtex.format_from_string(bibdata.to_string("bibtex"), style="plain", output_backend="plaintext")

        entries = {}
        # Keep citation output stable across Python versions and hash seeds.
        for r in sorted(references):
            try:
                entries[r] = bibdata.entries[r]
            except KeyError as ex:
                logger.warning(f"Could not find citation key: {r}")
                logger.debug(ex)
        bibdata_filtered = pybtex.database.BibliographyData(entries)
        return bibdata_filtered.to_string("bibtex")

    def save(self, filename, overwrite=False):
        '''
        Save the line list to a file, in VALD format.
        '''

        list_save_content = []
        # Output the header
        if self.header != '':
            if len(self._lines) > 0:
                wavelo = float(np.min(self._lines["wlcent"]))
                wavehi = float(np.max(self._lines["wlcent"]))
            else:
                wavelo = float(getattr(self, "_wavelo", 0.0))
                wavehi = float(getattr(self, "_wavehi", 0.0))

            vmicro = float(getattr(self, "_vmicro", 0.0))
            nlines = int(len(self._lines))
            list_save_content.append(
                f"{wavelo:11.4f}, {wavehi:10.4f},{nlines},{nlines},{vmicro:4.1f}, "
                "Wavelength region, Lines selected, Lines processed, Vmicro\n"
            )
        
        # 2. Output each line in wavelength 
        if self.lineformat == 'long':
            if self.valdtype == 'extract_stellar':
                line_header = '                                                                     Lande factors       Damping parameters  Central\nSpec Ion       WL_air(A)  log gf* E_low(eV) J lo E_up(eV)  J up  lower   upper    mean   Rad.   Stark  Waals  depth'
            elif self.valdtype == 'extract_all':
                line_header = '''                                                                     Lande factors        Damping parameters\nElm Ion       WL_air(A)  log gf* E_low(eV) J lo  E_up(eV) J up   lower   upper    mean   Rad.  Stark    Waals'''
        elif self.lineformat == 'short':
            if self.valdtype == 'extract_stellar':
                line_header = '''                                                 Damping parameters   Lande  Central\nSpec Ion       WL_air(A) Excit(eV) Vmic log gf*  Rad.   Stark  Waals  factor  depth  Reference'''
            elif self.valdtype == 'extract_all':
                line_header = '''                                             Damping parameters   Lande\nElm Ion       WL_air(A) Excit(eV) log gf*   Rad.  Stark    Waals  factor   References'''
        else:
            raise ValueError('VALD line format not recognized.')
        list_save_content.append(line_header.replace("WL_air", "WL_" + self.medium))

        if self.lineformat == 'long':
            if self.valdtype == 'extract_stellar':
                def line_to_text(row):
                    width = 21 - len(row["species"])
                    return f"'{row['species']}',{row['wlcent']:{width}.5f},{row['gflog']:7.3f},{row['excit']:8.4f},{row['j_lo']:5.1f},{row['e_upp']:8.4f},{row['j_up']:5.1f},{row['lande_lower']:7.3f},{row['lande_upper']:7.3f},{row['lande']:7.3f},{row['gamrad']:6.3f},{row['gamqst']:6.3f},{row['gamvw']:6.3f},{row['depth']:6.3f},\n'  {row['couple_lower']}   {row['term_lower']:>83}'\n'  {row['couple_upper']}   {row['term_upper']:>83}'\n'{row['reference']}'" 
            elif self.valdtype == 'extract_all':
                def line_to_text(row):
                    width = 20 - len(row["species"])
                    return f"'{row['species']}',{row['wlcent']:{width}.5f},{row['gflog']:8.3f},{row['excit']:8.4f},{row['j_lo']:5.1f},{row['e_upp']:8.4f},{row['j_up']:5.1f},{row['lande_lower']:7.3f},{row['lande_upper']:7.3f},{row['lande']:7.3f},{row['gamrad']:6.3f},{row['gamqst']:6.3f},{row['gamvw']:6.3f},\n  {row['couple_lower']}   {row['term_lower']:>83}\n  {row['couple_upper']}   {row['term_upper']:>83}\n'{row['reference']}'" 
        elif self.lineformat == 'short':
            if self.valdtype == 'extract_stellar':
                def line_to_text(row):
                    width = 21 - len(row["species"])
                    return f"'{row['species']}',{row['wlcent']:{width}.5f},{row['excit']:8.4f},{row['vmic']:4.1f},{row['gflog']:7.3f},{row['gamrad']:6.3f},{row['gamqst']:6.3f},{row['gamvw']:6.3f},{row['lande']:7.3f},{row['depth']:6.3f}, '{row['reference']}'" 
            elif self.valdtype == 'extract_all':
                def line_to_text(row):
                    width = 20 - len(row["species"])
                    return f"'{row['species']}',{row['wlcent']:{width}.5f},{row['excit']:9.3f},{row['gflog']:7.3f},{row['gamrad']:6.3f},{row['gamqst']:6.3f},{row['gamvw']:6.3f},{row['lande']:7.3f},'{row['reference']}'" 
        rows, footer = self._export_references()
        line_text = list(rows.apply(line_to_text, axis=1).values) if len(rows) else []
        list_save_content += line_text
        
        # Only for extract_stellar: add model and abund
        if self.valdtype == 'extract_stellar':
            list_save_content.append(f"'{self.atmo}',")
            pattern = self.abund.get_pattern(type="H=12")
            abund_text = ''
            count = 1
            for ele in pattern.keys():
                abund_text += f"'{ele:<2}:{pattern[ele]:6.2f}',"
                if ele == 'He' or (count-2) % 6 == 0:
                    abund_text += '\n'
                count += 1
            abund_text += "'END'"
            list_save_content += [abund_text]
        
        # 4. Output references
        list_save_content += footer
        list_save_content = [ele if ele[-1:] == '\n' else ele+'\n' for ele in list_save_content]

        if exists(filename) and not overwrite:
            raise FileExistsError(f"The file '{filename}' already exists. Use overwrite=True to overwrite it.")
        else:
            # 如果文件不存在，直接写入
            with open(filename, 'w') as file:
                file.writelines(list_save_content)

    def append(self, linelist):
        # Keep the per-extraction bibliography with its original numbering.
        # Remapping, when necessary, is confined to a temporary ASCII export.
        footers = dict(getattr(self, "_source_footers", {}))
        if isinstance(linelist, ValdFile):
            footers.update(getattr(linelist, "_source_footers", {}))
        super().append(linelist)
        self._source_footers = footers
        if self.valdtype == "extract_stellar":
            fields = self.header.split(",")
            fields[2] = str(len(self))
            self.header = ",".join(fields)
        return self

    @staticmethod
    def merge_list(vlist_1, vlist_2):
        """Combine compatible VALD lists using source, transition and component evidence."""
        if vlist_1.unit != vlist_2.unit or vlist_1.medium != vlist_2.medium:
            raise ValueError("Unit and medium must match")
        result = vlist_1.copy().append(vlist_2)
        result._lines.reset_index(drop=True, inplace=True)
        return result

    def _export_references(self):
        """Build consistent VALD bibliography numbers on a temporary export."""
        states = set(self._lines["isotope_declaration"].fillna("missing"))
        if len(states) > 1 or "contradictory" in states:
            raise ValdError("Conflicting isotope declarations: save as .sme or select one extraction")
        state = next(iter(states), self._isotope_declaration)
        rows = self._lines
        sources = list(dict.fromkeys(self._lines["isotope_source_id"].tolist()))
        if len(sources) <= 1:
            footer = self._source_footers.get(sources[0], self._ref_record) if sources else self._ref_record
            footer = [line for line in footer if not DECLARATION.search(line)]
        else:
            # Keep numbered bibliography entries unambiguous across extractions.
            by_number, remap = {}, {}
            for source in sources:
                mapping = {}
                for n, description in _bibliography(self._source_footers.get(source, [])).items():
                    new = n
                    if n in by_number and description != by_number[n]:
                        new = next((i for i, desc in by_number.items() if desc == description),
                                   max(by_number) + 1)
                    by_number[new] = description
                    if new != n:
                        mapping[n] = new
                if mapping:
                    remap[source] = mapping
            if remap:
                block, entry, _, _ = self._reference_patterns(self.lineformat)
                refs = []
                for ref, source in zip(rows["reference"], rows["isotope_source_id"]):
                    if source in remap:
                        match = block.search(ref)
                        if not match:
                            raise ValdError(f"Cannot renumber an ambiguous VALD reference from {source}: {ref}")
                        def renumber(m):
                            number = re.match(r"\d+", m[0])
                            new = remap[source].get(int(number[0]), number[0])
                            return str(new) + m[0][number.end():]
                        ref = ref[:match.start()] + entry.sub(renumber, match[0]) + ref[match.end():]
                    refs.append(ref)
                rows = rows.assign(reference=refs)
            footer = ["References:\n", *(f"{i:3}. {text}\n" for i, text in sorted(by_number.items()))]
        if state in ("scaled", "unscaled"):
            word = "NOT " if state == "unscaled" else ""
            footer.insert(0, f"* oscillator strengths were {word}scaled by the solar isotopic ratios.\n")
        return rows, footer
