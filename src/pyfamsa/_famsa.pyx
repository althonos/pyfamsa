# coding: utf-8
# cython: language_level=3
"""Bindings to FAMSA, an algorithm for fast multiple sequence alignments.

Attributes:
    FAMSA_ALPHABET (`str`): The alphabet used by default by FAMSA to encode
        sequences with ordinal encoding.
    MIQS (`~scoring_matrices.ScoringMatrix`): The MIQS scoring matrix proposed
        by Yamada & Tomii (2014), used by default in FAMSA for scoring
        alignments until ``v2.3.0``.
    PFASUM31 (`~scoring_matrices.ScoringMatrix`): The PFASUM31 scoring matrix
        proposed by Keul & Hess (2017).
    PFASUM43 (`~scoring_matrices.ScoringMatrix`): The PFASUM43 scoring matrix
        proposed by Keul & Hess (2017) and used by default in FAMSA for
        scoring alignments since ``v2.3.0``.
    PFASUM60 (`~scoring_matrices.ScoringMatrix`): The PFASUM60 scoring matrix
        proposed by Keul & Hess (2017).

References:
    - Deorowicz, S., Debudaj-Grabysz, A., Gudyś, A. (2016)
      *FAMSA: Fast and accurate multiple sequence alignment of huge protein
      families*. Scientific Reports, 6, 33964. :doi:`10.1038/srep33964`.
    - Yamada, K., Tomii, K. (2014).
      *Revisiting amino acid substitution matrices for identifying distantly
      related proteins*. Bioinformatics (Oxford, England), 30(3), 317-325.
      :doi:`10.1093/bioinformatics/btt694`. :pmid:`24281694`.
    - Keul, F., Hess, M. (2017).
      *PFASUM: a substitution matrix from Pfam structural alignments*.
      BMC Bioinformatics 18, 293 (2017). :doi:`10.1186/s12859-017-1703-z`.

"""

# --- C imports --------------------------------------------------------------

from cpython cimport Py_buffer
from cpython.memoryview cimport PyMemoryView_FromMemory
from cpython.buffer cimport PyBUF_FORMAT, PyBUF_READ
from cpython.bytes cimport (
    PyBytes_FromStringAndSize,
    PyBytes_AsStringAndSize,
    PyBytes_AsString,
)
from cpython.unicode cimport (
    PyUnicode_AsUTF8AndSize,
    PyUnicode_FromStringAndSize
)

from libc.stdint cimport uint32_t, uint64_t, SIZE_MAX
from libc.string cimport memset
from libc.math cimport roundf
from libcpp cimport bool
from libcpp.algorithm cimport transform, find, fill
from libcpp.memory cimport shared_ptr, make_shared
from libcpp.utility cimport move
from libcpp.pair cimport pair
from libcpp.vector cimport vector
from libcpp.string cimport string
from libcpp.string_view cimport string_view

cimport famsa.core.version
cimport famsa.core.scoring_matrix
from famsa.core cimport score_t, symbol_t, GAP, GUARD, UNKNOWN_SYMBOL, NO_AMINOACIDS, cost_cast_factor
from famsa.core.params cimport CParams, Mode, ON, OFF, AUTO
from famsa.core.sequence cimport CSequence, CGappedSequence, mapping_table
from famsa.msa cimport CFAMSA
from famsa.tree cimport GT, node_t
from famsa.tree.guide_tree cimport GuideTree as CGuideTree
from famsa.tree.newick_parser cimport NewickParser
from famsa.tree.abstract_tree_generator cimport AbstractTreeGenerator
from famsa.utils.memory_monotonic cimport memory_monotonic_safe
# from famsa.utils.log cimport Log, LEVEL_NORMAL, LEVEL_DEBUG, LEVEL_VERBOSE

from scoring_matrices.lib cimport ScoringMatrix

cdef extern from "<ctype.h>" nogil:
    int isalpha(int)
    int tolower(int)

# --- Python imports ---------------------------------------------------------

import datetime
import collections
import functools
import os

__version__ = PROJECT_VERSION

# --- Matrix constants -------------------------------------------------------

cdef extern from *:
    """
    double* get_matrix(const std::string& name) {
        ScoringMatrices::matrix_type_t matrix = ScoringMatrices::fromString(name);
        return &(ScoringMatrices::get_matrix(matrix)[0][0]);
    }
    """
    double* get_matrix(const string&) except +


FAMSA_ALPHABET = PyUnicode_FromStringAndSize(mapping_table, 24)

cdef ScoringMatrix _make_matrix(str name):
    cdef list    row
    cdef list    weights = []
    cdef double* matrix  = get_matrix(name.encode("ascii"))

    for i in range(NO_AMINOACIDS):
        row = []
        for j in range(NO_AMINOACIDS):
            row.append(matrix[i*24 + j])
        weights.append(row)
    return ScoringMatrix(
        weights,
        alphabet=FAMSA_ALPHABET,
        name=name,
    )

MIQS = _make_matrix("MIQS")
PFASUM31 = _make_matrix("PFASUM31")
PFASUM43 = _make_matrix("PFASUM43")
PFASUM60 = _make_matrix("PFASUM60")

# Log.getInstance(LEVEL_NORMAL).enable()
# Log.getInstance(LEVEL_VERBOSE).enable()
# Log.getInstance(LEVEL_DEBUG).enable()


# --- Version info about the wrapped FAMSA code ------------------------------

def famsa_info():
    """Get information about the embedded FAMSA version.

    This function returns an anonymous named tuple with attributes
    ``version``, ``version_info``, ``date`` and ``authors`` that can
    be used to get the build information from FAMSA.

    Example:
        >>> info = famsa_info()
        >>> info.version
        '2.5.2'
        >>> info.date
        datetime.date(2026, 3, 23)

    """
    _VersionInfo = collections.namedtuple("_VersionInfo", ["major", "minor", "micro"])
    _Info = collections.namedtuple("_Info", ["version", "version_info", "date", "authors"])
    major, minor, micro = map(int, famsa.core.version.FAMSA_VER.split(b"."))
    version_info = _VersionInfo(major=major, minor=minor, micro=micro)
    date = datetime.datetime.strptime(famsa.core.version.FAMSA_DATE.decode(), '%Y-%m-%d').date()
    version = famsa.core.version.FAMSA_VER.decode()
    authors = list(map(str.strip, famsa.core.version.FAMSA_AUTHORS.decode().split(",")))
    return _Info(version=version, version_info=version_info, date=date, authors=authors)


# --- Utils ------------------------------------------------------------------

cdef extern from *:
    """
    void sort_sequences(vector<CSequence*>& sequences) {
        std::stable_sort(sequences.begin(), sequences.end(), [](const CSequence* a, const CSequence* b) -> bool {
          return a->length > b->length || (a->length == b->length && std::lexicographical_compare(a->data, a->data + a->data_size, b->data, b->data + b->data_size));
        });
    }
    void shuffle_sequences(vector<CSequence*>& sequences, int shuffle) {
        std::mt19937 mt(shuffle);
        std::shuffle(sequences.begin(), sequences.end(), mt);
    }
    """
    void sort_sequences(vector[CSequence*]& sequences)
    void shuffle_sequences(vector[CSequence*]& sequences, int shuffle)

# --- Classes ----------------------------------------------------------------

cdef class Sequence:
    """A digitized sequence.
    """

    # --- Magic methods ------------------------------------------------------

    def __init__(self, bytes id, object sequence):
        """__init__(self, id, sequence)\n--\n

        Create a new sequence.

        Arguments:
            id (`bytes`): The sequence identifier.
            sequence (`str`, `bytes` or byte-like object): The sequence
                contents, either as a Python string, or a byte-like
                object interpreted as an ASCII string.

        Raises:
            `ValueError`: when initializing an empty sequence.

        """
        cdef const unsigned char[::1] buf
        cdef string_view              view
        cdef const char*              data   = NULL
        cdef Py_ssize_t               length = -1

        if isinstance(sequence, str):
            data = PyUnicode_AsUTF8AndSize(sequence, &length)
        elif isinstance(sequence, bytes):
            PyBytes_AsStringAndSize(sequence, <char**> &data, &length)
        else:
            buf = sequence
            length = buf.shape[0]
            data = <const char*> &buf[0]

        if length > 0:
            view = string_view(data, length)

        if view.size() == 0:
            raise ValueError("Cannot create an empty sequence")

        self._cseq.reset(new CSequence(id, view, 0, NULL))
        self._shape[0] = self._cseq.get().length

    def __copy__(self):
        return self.copy()

    def __getbuffer__(self, Py_buffer* buffer, int flags):
        if flags & PyBUF_FORMAT:
            buffer.format = b"b"
        else:
            buffer.format = NULL
        buffer.buf = self._cseq.get().data
        buffer.internal = NULL
        buffer.itemsize = sizeof(symbol_t)
        buffer.len = self._shape[0] * sizeof(symbol_t)
        buffer.ndim = 1
        buffer.obj = self
        buffer.readonly = 1
        buffer.shape = self._shape
        buffer.suboffsets = NULL
        buffer.strides = NULL

    def __repr__(self):
        cdef str ty = type(self).__name__
        return f"{ty}({self.id!r}, {self.sequence!r})"

    def __reduce__(self):
        return type(self), (self.id, self.sequence)

    # --- Properties ---------------------------------------------------------

    @property
    def id(self):
        """`bytes`: The identifier of the sequence.
        """
        return <bytes> self._cseq.get().id

    @property
    def sequence(self):
        """`bytes`: The symbols of the sequence as an ASCII string.
        """
        # code from `CSequence::DecodeSequence`
        cdef uint32_t               i
        cdef uint64_t               j
        cdef bytes                  seq
        cdef char*                  mem
        cdef const CSequence*       cseq
        cdef const pair[int, char]* extra

        cseq = self._cseq.get()
        seq = PyBytes_FromStringAndSize(NULL, cseq.length)
        mem = PyBytes_AsString(seq)
        j   = 0

        with nogil:
            for i in range(cseq.length):
                if cseq.data[i] == GUARD:
                    continue
                elif cseq.data[i] == GAP:
                    assert j < cseq.length
                    mem[j] = b'-'
                else:
                    assert j < cseq.length
                    mem[j] = mapping_table[cseq.data[i]]
                j += 1

            for i in range(cseq.extra_symbols.size()):
                extra = &cseq.extra_symbols[i]
                assert extra.first < cseq.length
                mem[extra.first] = extra.second
            for i in range(j):
                assert j < cseq.length
                if isalpha(mem[i]) and not cseq.uppercase[i]:
                    mem[i] = tolower(mem[i])

        return seq

    @property
    def size(self):
        """`int`: The number of symbols in the sequence.
        """
        return self._gseq.get().size

    # --- Methods ------------------------------------------------------------

    cpdef Sequence copy(self):
        """Copy the sequence data, and return the copy.
        """
        cdef Sequence seq = Sequence.__new__(Sequence)
        seq._cseq = self._cseq
        seq._shape = self._shape
        return seq


cdef class GappedSequence:
    """A gapped sequence, storing a single row in an alignment.

    Internally, gapped sequences are not stored in a single string in FAMSA,
    but using a gap counter for each position. This allows saving a lot of
    memory for alignments containing lots of gaps, but adds some overhead to
    decode the full sequence.

    """

    # --- Magic methods ------------------------------------------------------

    def __init__(self, bytes id, bytes sequence):
        """__init__(self, id, sequence)\n--\n

        Create a new sequence.

        Arguments:
            id (`bytes`): The sequence identifier.
            sequence (`bytes`): The sequence contents.

        Raises:
            `ValueError`: when initializing an empty sequence.

        """
        cdef const unsigned char[::1] buf
        cdef string_view              view
        cdef const char*              data   = NULL
        cdef Py_ssize_t               length = -1

        if isinstance(sequence, str):
            data = PyUnicode_AsUTF8AndSize(sequence, &length)
        elif isinstance(sequence, bytes):
            PyBytes_AsStringAndSize(sequence, <char**> &data, &length)
        else:
            buf = sequence
            length = buf.shape[0]
            data = <const char*> &buf[0]

        if length > 0:
            view = string_view(data, length)

        if view.size() == 0:
            raise ValueError("Cannot create an empty sequence")
        self._gseq.reset(new CGappedSequence(id, sequence, 0, NULL))

    def __repr__(self):
        cdef str ty = self.__class__.__name__
        return f"{ty}({self.id!r}, {self.sequence!r})"

    def __reduce__(self):
        return type(self), (self.id, self.sequence)

    def __copy__(self):
        return self.copy()

    # --- Properties ---------------------------------------------------------

    @property
    def id(self):
        """`bytes`: The identifier of the gapped sequence.
        """
        return <bytes> self._gseq.get().id

    @property
    def sequence(self):
        """`bytes`: The symbols of the gapped sequence as an ASCII string.
        """
        # code from `CSequence::DecodeSequence` without inplace modification
        cdef uint32_t               i
        cdef uint64_t               j
        cdef char                   symbol
        cdef const CGappedSequence* gseq
        cdef bytes                  seq
        cdef char*                  mem
        cdef string                 symbols
        cdef const pair[int, char]* extra

        gseq = self._gseq.get()
        seq = PyBytes_FromStringAndSize(NULL, gseq.gapped_size)
        mem = PyBytes_AsString(seq)
        j   = 0

        with nogil:
            # Decode ungapped symbols to temporary string
            for i in range(1, gseq.size+1):
                symbols.push_back(mapping_table[gseq.symbols[i]])
            for i in range(gseq.extra_symbols.size()):
                extra = &gseq.extra_symbols[i]
                assert extra.first < gseq.size
                symbols[extra.first] = extra.second

            # starting gaps
            assert j < gseq.gapped_size
            memset(mem + j, b'-', gseq.n_gaps[0])
            j += gseq.n_gaps[0]

            # insert gaps and correct lowercase if needed
            for i in range(1, gseq.size+1):
                symbol = symbols[i - 1]
                if isalpha(symbol) and not gseq.uppercase[i - 1]:
                    symbol = tolower(symbol)
                assert j < gseq.gapped_size
                mem[j] = symbol
                j += 1
                assert j < gseq.gapped_size
                memset(mem + j, b'-', gseq.n_gaps[i])
                j += gseq.n_gaps[i]

        return seq

    @property
    def size(self):
        """`int`: The number of symbols in the sequence, excluding gaps.
        """
        return self._gseq.get().size

    @property
    def gapped_size(self):
        """`int`: The number of symbols in the sequence, including gaps.
        """
        return self._gseq.get().gapped_size

    # --- Methods ------------------------------------------------------------

    cpdef GappedSequence copy(self):
        """Copy the sequence data, and return the copy.
        """
        cdef GappedSequence gseq = GappedSequence.__new__(GappedSequence)
        gseq._gseq = self._gseq
        return gseq


cdef class Alignment:
    """An alignment, stored as a list of `GappedSequence` objects.

    An alignment can be created from an iterable of `GappedSequence` that
    are all the same gapped size::

        >>> s1 = GappedSequence(b"seq1", b"MA-WMRLLPL")
        >>> s2 = GappedSequence(b"seq2", b"MALWTR-RPL")
        >>> alignment = Alignment([s1, s2])

    The individual rows of the alignment can be accessed using the usual
    indexing operation, and the alignment can be sliced to select only
    certain rows::

        >>> alignment[0].id
        b'seq1'
        >>> len(alignment[:1])
        1

    """

    # --- Magic methods ------------------------------------------------------

    def __init__(self, object sequences = ()):
        """__init__(self, sequences=())\n--\n

        Create a new alignment containing the provided sequences.

        Arguments:
            sequences (iterable of `GappedSequence`): The gapped sequences
                to store in the alignment.

        Raises:
            `ValueError`: When the given sequences are not all of the same
                gapped size, thus are not forming a proper alignment.

        """
        cdef GappedSequence   gseq
        cdef CGappedSequence* seq
        cdef int              i
        cdef size_t           gsize
        cdef size_t           width = SIZE_MAX

        self._msa.clear()
        for i, gseq in enumerate(sequences):
            gsize = gseq._gseq.get().gapped_size
            if width == SIZE_MAX:
                width = gsize
            elif gsize != width:
                raise ValueError(f"sequence sizes mismatch: {gsize} != {width}")
            # seq = new CGappedSequence(gseq._gseq[0])
            # seq.original_no = seq.sequence_no = i
            self._msa.push_back(gseq._gseq)

    def __reduce__(self):
        return type(self), (list(self),)

    def __len__(self):
        return self._msa.size()

    def __getitem__(self, object index):
        cdef GappedSequence   gapped
        cdef CGappedSequence* gseq
        cdef ssize_t          index_
        cdef Alignment        ali
        cdef size_t           length = self._msa.size()

        if isinstance(index, slice):
            indices = range(*index.indices(length))
            ali = Alignment.__new__(Alignment)
            for i in indices:
                ali._msa.push_back(self._msa[i])
            return ali
        else:
            index_ = index
            if index_ < 0:
                index_ += self._msa.size()
            if index_ < 0 or index_ >= <ssize_t> self._msa.size():
                raise IndexError(index)
            gapped = GappedSequence.__new__(GappedSequence)
            gapped._gseq = self._msa[index_]
            return gapped

    # --- Methods ------------------------------------------------------------

    cpdef Alignment copy(self):
        """Copy the sequence object, and return the copy.
        """
        cdef shared_ptr[CGappedSequence] gseq
        cdef Alignment                   ali  = Alignment.__new__(Alignment)

        with nogil:
            for gseq in self._msa:
                ali._msa.push_back(gseq)

        return ali

cdef dict _ALIGNER_DEFAULTS = {
    "threads": 0,
    "guide_tree": "sl",
    "tree_heuristic": None,
    "n_refinements": 100,
    "keep_duplicates": False,
    "refine": None,
    "scoring_matrix": None,
    "medoid_threshold": 2000,
    "medoid_seeds": 100,
    "medoid_sample": 2000,
    "medoid_evaluations": 1,
    "cluster_fraction": 0.1,
    "cluster_iters": 2,
}

cdef class Aligner:
    """A single FAMSA aligner.

    Attributes:
        scoring_matrix (`~scoring_matrices.ScoringMatrix`): The scoring
            matrix used for scoring alignments.

    .. versionadded:: 0.4.0
       The ``scoring_matrix`` attribute.

    """

    # --- Magic methods ------------------------------------------------------

    def __cinit__(self):
        self._params.reset(new CParams())
        self._params.get().verbose_mode = True
        self._params.get().very_verbose_mode = True
        self._params.get().n_threads = 1

    def __init__(
        self,
        *,
        size_t threads=_ALIGNER_DEFAULTS["threads"],
        object guide_tree=_ALIGNER_DEFAULTS["guide_tree"],
        object tree_heuristic=_ALIGNER_DEFAULTS["tree_heuristic"],
        size_t n_refinements=_ALIGNER_DEFAULTS["n_refinements"],
        bool keep_duplicates=_ALIGNER_DEFAULTS["keep_duplicates"],
        object refine=_ALIGNER_DEFAULTS["refine"],
        object scoring_matrix=_ALIGNER_DEFAULTS["scoring_matrix"],
        size_t medoid_threshold=_ALIGNER_DEFAULTS["medoid_threshold"],
        size_t medoid_seeds=_ALIGNER_DEFAULTS["medoid_seeds"],
        size_t medoid_sample=_ALIGNER_DEFAULTS["medoid_sample"],
        size_t medoid_evaluations=_ALIGNER_DEFAULTS["medoid_evaluations"],
        double cluster_fraction=_ALIGNER_DEFAULTS["cluster_fraction"],
        size_t cluster_iters=_ALIGNER_DEFAULTS["cluster_iters"],
    ):
        """__init__(self, *, threads=0, guide_tree="sl", tree_heuristic=None, n_refinements=100, keep_duplicates=False, refine=None, scoring_matrix=None, medoid_threshold=0, medoid_seeds=100, medoid_sample=2000, medoid_evaluations=1, cluster_fraction=0.1, cluster_iters=2)\n--\n

        Create a new aligner with the given configuration.

        Keyword Arguments:
            threads (`int`): The number of threads to use for parallel
                computations. If *0* given (the default), use `os.cpu_count`
                to spawn one thread per CPU on the host machine.
            guide_tree (`str`): The method for building the guide tree.
                Supported values are: ``sl`` for MST+Prim single linkage,
                ``slink`` for SLINK single linkage, ``upgma`` for UPGMA,
                ``nj`` for neighbour joining.
            tree_heuristic (`str` or `None`): The heuristic to use for
                constructing the tree. Supported values are: ``medoid`` for
                medoid trees, ``part`` for part trees, or `None` to disable
                heuristics.
            n_refinements (`int`): The number of refinement iterations to
                run.
            keep_duplicates (`bool`): Set to `True` to avoid discarding
                duplicate sequences before building trees or alignments.
            refine (`bool` or `None`): Set to `True` to force refinement,
                `False` to disable refinement, or leave as `None` to disable
                refinement automatically for sets of more than 1000 sequences.
            scoring_matrix (`~scoring_matrices.ScoringMatrix` or `str`): The
                scoring matrix to use for scoring alignments. By default, the
                *PFAMSUM43* matrix is used, like in the C++ FAMSA
                implementation since ``v2.3.0``.
            medoid_threshold (`int`): The minimum number of sequences a
                set must contain for medoid trees to be used, if enabled
                with ``tree_heuristic``.
            medoid_seeds (`int`): The number of trees to select for seeding
                the medoid trees with PartTree.
            medoid_sample (`int`): The number of sequences to use to perform
                clustering.
            medoid_evaluations (`int`): The number of evaluations to perform
                while building the medoid trees.
            cluster_fraction (`float`): The fraction of data points to select
                to estimate a guide tree with the PartTree algorithm.
            cluster_iters (`int`): The number of iterations to identify 
                starting nodes while estimating a guide tree with the 
                PartTree algorithm.

        .. versionadded:: 0.4.0
           The ``scoring_matrix`` argument.

        .. versionchanged:: 0.6.0
           Default ``scoring_matrix`` changed from *MIQS* to *PFASUM43*.

        .. versionchanged:: 0.6.1
           ``scoring_matrix`` supports alphabets subsets of `FAMSA_ALPHABET`.

        .. versionadded:: 0.7.0
            The ``medoid_seeds``, ``medoid_sample``, ``medoid_evaluations``,
            ``cluster_fraction`` and ``cluster_iters`` arguments.

        """
        self._params.get().keepDuplicates = keep_duplicates
        self._params.get().n_refinements = n_refinements

        if refine is True:
            self._params.get().refinement_mode = Mode.ON
        elif refine is False:
            self._params.get().refinement_mode = Mode.OFF
        elif refine is None:
            self._params.get().refinement_mode = Mode.AUTO
        else:
            raise ValueError(f"Invalid value for `refine` argument: {refine!r}")

        if threads == 0:
            self._params.get().n_threads = os.cpu_count() or 1
        elif threads >= 1:
            self._params.get().n_threads = threads
        else:
            raise ValueError("`threads` argument must be positive")

        if guide_tree == "sl":
            self._params.get().gt_method = GT.Method.MST_Prim
        elif guide_tree == "slink":
            self._params.get().gt_method = GT.Method.SLINK
        elif guide_tree == "upgma":
            self._params.get().gt_method = GT.Method.UPGMA
        elif guide_tree == "nj":
            self._params.get().gt_method = GT.Method.NJ
        else:
            raise ValueError(f"Invalid value for `guide_tree` argument: {guide_tree!r}")

        if tree_heuristic is None:
            self._params.get().gt_heuristic = GT.Heuristic.None
        elif tree_heuristic == 'medoid':
            self._params.get().gt_heuristic = GT.Heuristic.ClusterTree
        elif tree_heuristic == 'parttree':
            self._params.get().gt_heuristic = GT.Heuristic.PartTree
        else:
            raise ValueError(f"Invalid value for `tree_heuristic` argument: {tree_heuristic!r}")

        if cluster_fraction <= 0.0 or cluster_fraction > 1.0:
            raise ValueError(f"Invalid value for `cluster_fraction` argument: {cluster_fraction!r}")
        if medoid_threshold < medoid_seeds:
            raise ValueError(f"Cannot have `medoid_seeds` ({medoid_seeds}) larger than `medoid_threshold` ({medoid_threshold})")
        self._params.get().medoid.threshold = medoid_threshold
        self._params.get().medoid.num_seeds = medoid_seeds
        self._params.get().medoid.sample_size = medoid_sample
        self._params.get().medoid.num_evaluations = medoid_evaluations
        self._params.get().medoid.cluster_iters = cluster_iters
        self._params.get().medoid.cluster_fraction = cluster_fraction

        if scoring_matrix is None:
            self.scoring_matrix = PFASUM43
        elif isinstance(scoring_matrix, str):
            scoring_matrix = ScoringMatrix.from_name(scoring_matrix)
            diff = set(scoring_matrix.alphabet).difference(FAMSA_ALPHABET)
            if diff:
                raise ValueError("invalid symbols in scoring matrix alphabet: {!r}".format(''.join(diff)))
            self.scoring_matrix = scoring_matrix
        elif isinstance(scoring_matrix, ScoringMatrix):
            diff = set(scoring_matrix.alphabet).difference(FAMSA_ALPHABET)
            if diff:
                raise ValueError("invalid symbols in scoring matrix alphabet: {!r}".format(''.join(diff)))
            self.scoring_matrix = scoring_matrix
        else:
            ty = type(scoring_matrix).__name__
            raise TypeError(f"expected str or ScoringMatrix, found {ty}")

    def __reduce__(self):
        args = { arg: getattr(self, arg) for arg in _ALIGNER_DEFAULTS.keys() }
        return functools.partial(type(self), **args), ()

    def __repr__(self):
        cdef list args = []
        cdef str  ty   = type(self).__name__
        
        for arg, default in _ALIGNER_DEFAULTS.items():
            val = getattr(self, arg)
            if arg == "scoring_matrix":
                if val is not PFASUM43:
                    args.append(f"{arg}={val!r}")
            else:
                if val != default:
                    args.append(f"{arg}={val!r}")
        
        return f"{ty}({', '.join(args)})"

    # --- Properties ---------------------------------------------------------

    @property
    def threads(self):
        """`int`: The number of threads used for parallel processing.

        .. versionadded:: 0.7.0

        """
        return self._params.get().n_threads

    @property
    def guide_tree(self):
        """`str`: The name of the method used to build the guide tree.

        .. versionadded:: 0.7.0

        """
        cdef GT.Method method = self._params.get().gt_method
        if method == GT.Method.SLINK:
            return "slink"
        elif method == GT.Method.MST_Prim:
            return "sl"
        elif method == GT.Method.UPGMA:
            return "upgma"
        elif method == GT.Method.NJ:
            return "nj"
        else:
            raise ValueError(f"Invalid value for `guide_tree`: {method!r}")

    @property
    def tree_heuristic(self):
        """`str` or `None`: The heuristic for building the tree, if any.

        .. versionadded:: 0.7.0

        """
        cdef GT.Heuristic heuristic = self._params.get().gt_heuristic
        if heuristic == GT.Heuristic.None:
            return None
        elif heuristic == GT.Heuristic.PartTree:
            return "parttree"
        elif heuristic == GT.Heuristic.ClusterTree:
            return "medoid"
        else:
            raise ValueError(f"Invalid value for `heuristic_tree`: {heuristic!r}")

    @property
    def n_refinements(self):
        """`int`: The number of refinement iterations to run.

        .. versionadded:: 0.7.0

        """
        return self._params.get().n_refinements

    @property
    def keep_duplicates(self):
        """`bool`: Whether to keep duplicate sequences.

        .. versionadded:: 0.7.0

        """
        return self._params.get().keepDuplicates

    @property
    def refine(self):
        """`bool` or `None`: Whether the refinement is manually enabled.

        .. versionadded:: 0.7.0

        """
        cdef Mode refinement_mode = self._params.get().refinement_mode
        if refinement_mode == ON:
            return True
        elif refinement_mode == OFF:
            return False
        else:
            return None

    @property
    def medoid_threshold(self):
        """`int`: The minimum number of sequences for medoid trees to be used.

        .. versionadded:: 0.7.0

        """
        return self._params.get().medoid.threshold

    @property
    def medoid_seeds(self):
        """`int`: The number of trees to select for seeding the medoid trees with PartTree.

        .. versionadded:: 0.7.0

        """
        return self._params.get().medoid.num_seeds

    @property
    def medoid_sample(self):
        """`int`: The number of sequences to use to perform clustering.

        .. versionadded:: 0.7.0

        """
        return self._params.get().medoid.sample_size

    @property
    def medoid_evaluations(self):
        """`int`: The number of evaluations to perform for medoid trees.

        .. versionadded:: 0.7.0

        """
        return self._params.get().medoid.num_evaluations

    @property
    def cluster_fraction(self):
        """`int`: The fraction of data points for the PartTree algorithm.

        .. versionadded:: 0.7.0

        """
        return self._params.get().medoid.cluster_fraction

    @property
    def cluster_iters(self):
        """`int`: The number of iterations to identify starting nodes.

        .. versionadded:: 0.7.0

        """
        return self._params.get().medoid.cluster_iters


    # --- Methods ------------------------------------------------------------

    cdef int _copy_matrix(self, CFAMSA* famsa) except 1 nogil:
        cdef size_t        i
        cdef size_t        j
        cdef size_t        a
        cdef size_t        b
        cdef char*         q
        cdef size_t[25]    colmap
        cdef size_t        size   = self.scoring_matrix.size()
        cdef const float** matrix = self.scoring_matrix.matrix_ptr()
        cdef const char*   abc    = self.scoring_matrix.alphabet_ptr()

        assert abc != NULL
        assert matrix != NULL
        assert matrix[0] != NULL

        assert famsa.score_vector.size() == NO_AMINOACIDS
        assert famsa.score_matrix.size() == NO_AMINOACIDS

        # map the columns of the ScoringMatrix object to the indices
        # of the FAMSA ALPHABET (stored in mapping_table).
        for i in range(size):
            q = find(&mapping_table[0], &mapping_table[25], abc[i])
            if q == mapping_table + NO_AMINOACIDS + 1:
                raise ValueError("invalid character in scoring matrix")
            colmap[i] = <size_t> (q - mapping_table)

        # clear the matrix
        fill(famsa.score_vector.begin(), famsa.score_vector.end(), 0.0)
        for i in range(NO_AMINOACIDS):
            fill(famsa.score_matrix[i].begin(), famsa.score_matrix[i].end(), 0.0)

        # fill the matrix by mapping columns from the ScoringMatrix
        for i in range(size):
            a = colmap[i]
            famsa.score_vector[a] = <score_t> roundf(cost_cast_factor * matrix[i][i])
            for j in range(size):
                b = colmap[j]
                famsa.score_matrix[a][b] = <score_t> roundf(cost_cast_factor * matrix[i][j])

        return 0

    cdef int _check_sequences(self, vector[CSequence]& seqvec) except 1 nogil:
        cdef size_t      i
        cdef size_t      j
        cdef bool[25]    mask
        cdef symbol_t    s
        cdef CSequence*  cseq = NULL
        cdef const char* abc  = self.scoring_matrix.alphabet_ptr()
        cdef size_t      size = self.scoring_matrix.size()

        # create a mask saying which sequence symbols are supported by
        # the current scoring matrix
        fill(&mask[0], &mask[25], False)
        for i in range(size):
            q = find(&mapping_table[0], &mapping_table[25], abc[i])
            if q == mapping_table + NO_AMINOACIDS + 1:
                raise ValueError("invalid character in scoring matrix")
            mask[<size_t> (q - mapping_table)] = True
        # mask[UNKNOWN_SYMBOL] = True

        # validate sequences
        for i in range(seqvec.size()):
            cseq = &seqvec[i]
            if not cseq.extra_symbols.empty():
                raise ValueError(f"invalid character in sequence {i}: {chr(cseq.extra_symbols[0].second)!r} at position {cseq.extra_symbols[0].first}")
            for j in range(cseq.length):
                s = cseq.data[j]
                if not mask[s]:
                    raise ValueError(f"invalid character in sequence {i}: {chr(mapping_table[s])!r} ({s}) at position {j}")

    cpdef Alignment align(self, object sequences):
        """Align sequences together.

        Example:
            >>> aligner = Aligner()
            >>> seqs = [Sequence(b't1', b'MMYK'), Sequence(b't2', b'MYKLP')]
            >>> ali = aligner.align(seqs)
            >>> list(ali)
            [GappedSequence(b't1', b'MMYK--'), GappedSequence(b't2', b'-MYKLP')]

        Arguments:
            sequences (iterable of `~pyfamsa.Sequence`): An iterable
                yielding the digitized sequences to align.

        Returns:
            `~pyfamsa.Alignment`: The aligned sequences, in aligned format.

        Raises:
            `ValueError`: When the given sequences contain symbols that are
                not supported by the `Aligner.scoring_matrix`.
            `RuntimeError`: When the internal FAMSA failed to align the
                sequences.

        .. versionchanged:: 0.6.1
           Sequences are now checked against the `scoring_matrix` alphabet.

        """
        cdef int                      i
        cdef int                      j
        cdef CGappedSequence*         aligned
        cdef Sequence                 sequence
        cdef CSequence                cseq
        cdef CSequence*               cseqptr
        cdef vector[CSequence]        seqvec
        cdef vector[CGappedSequence*] gapvec
        cdef const float**            matrix
        cdef Alignment                alignment = Alignment.__new__(Alignment)
        cdef CFAMSA*                  famsa     = new CFAMSA(self._params.get()[0])

        try:
            # copy the aligner input and record sequence order
            for i, sequence in enumerate(sequences):
                cseq = CSequence(sequence._cseq.get()[0])
                cseq.sequence_no = cseq.original_no = i
                seqvec.push_back(move(cseq))
            with nogil:
                # validate the sequences against the scoring matrix alphabet
                self._check_sequences(seqvec)
                # copy score matrix weights
                self._copy_matrix(famsa)
                # align the input and extract the resulting alignment
                if seqvec.size() > 0:
                    if not famsa.ComputeMSA(seqvec):
                        raise RuntimeError("failed to align sequences")
                    # take ownership of the final alignment
                    for aligned in famsa.final_profile.data:
                        alignment._msa.emplace_back(aligned)
                    famsa.final_profile.data.clear()
        finally:
            del famsa

        return alignment

    cpdef Alignment align_profiles(self, Alignment profile1, Alignment profile2):
        """Align two profiles together.

        Profile-profile alignment computes a new alignment using sequences
        from the two input alignments while preserving the columns of each
        profile.

        Arguments:
            profile1 (`~pyfamsa.Alignment`): The first profile to align.
            profile2 (`~pyfamsa.Alignment`): The second profile to align.

        Returns:
            `~pyfamsa.Alignment`: The resulting profile-profile alignment.

        .. versionadded:: 0.5.0

        """
        cdef int                      i
        cdef int                      j
        cdef CGappedSequence*         aligned
        cdef Sequence                 sequence
        cdef CSequence                cseq
        cdef vector[CSequence]        seqvec
        cdef vector[CGappedSequence*] gapvec
        cdef const float**            matrix
        cdef Alignment                alignment = Alignment.__new__(Alignment)
        cdef CFAMSA*                  famsa     = new CFAMSA(self._params.get()[0])

        try:
            with nogil:
                famsa.adjustParams(profile1._msa.size() + profile2._msa.size())
                # copy score matrix weights
                self._copy_matrix(famsa)
                # align profiles
                if not famsa.alignProfiles(profile1._msa, profile2._msa):
                    raise RuntimeError("failed to align profiles")
                # take ownership of the final alignment
                for aligned in famsa.final_profile.data:
                    alignment._msa.emplace_back(aligned)
                famsa.final_profile.data.clear()
        finally:
            del famsa

        return alignment

    cpdef GuideTree build_tree(self, object sequences):
        """Build a tree from the given sequences.

        Arguments:
            sequences (iterable of `~pyfamsa.Sequence`): An iterable
                yielding the digitized sequences to build a tree from.

        Returns:
            `~pyfamsa.GuideTree`: The guide tree obtained from the sequences.

        Raises:
            `ValueError`: When the given sequences contain symbols that are
                not supported by the `Aligner.scoring_matrix`.
            `RuntimeError`: When the internal FAMSA failed to align the
                sequences.

        .. versionchanged:: 0.6.1
           Sequences are now checked against the `scoring_matrix` alphabet.

        """
        cdef size_t                            i
        cdef Sequence                          sequence
        cdef CSequence                         cseq
        cdef vector[CSequence]                 seqvec
        cdef vector[CSequence*]                ptrvec
        cdef shared_ptr[AbstractTreeGenerator] gen
        cdef vector[int]                       og2map
        cdef const float**                     matrix
        cdef CFAMSA*                           famsa    = new CFAMSA(self._params.get()[0])
        cdef GuideTree                         tree     = GuideTree.__new__(GuideTree)

        try:
            # copy the aligner input and record original order
            for i, sequence in enumerate(sequences):
                cseq = CSequence(sequence._cseq.get()[0])
                cseq.sequence_no = cseq.original_no = i
                seqvec.push_back(move(cseq))
            with nogil:
                # copy score matrix weights
                self._copy_matrix(famsa)
                # validate the sequences against the scoring matrix alphabet
                self._check_sequences(seqvec)
                # sort sequences and record pointers
                if seqvec.size() > 0:
                    famsa.sortAndExtendSequences(seqvec)
                for i in range(seqvec.size()):
                    og2map.push_back(i)
                    ptrvec.push_back(&seqvec.data()[i])
                    tree._names.push_back(move(CSequence(seqvec[i].id, string_view(), i, NULL)))
                # remove duplicates and record sequence order
                if not self._params.get().keepDuplicates:
                    famsa.removeDuplicates(ptrvec, og2map)
                for i in range(ptrvec.size()):
                    ptrvec[i].sequence_no = i
                # generate tree
                if ptrvec.size() > 1:
                    gen = famsa.createTreeGenerator(self._params.get()[0])
                    gen.get().call(ptrvec, tree._tree.raw() )
                elif ptrvec.size() == 1:
                    tree._tree.raw().push_back(node_t(-1, -1))
        finally:
            del famsa

        # return the result tree
        tree._tree.fromUnique(og2map)
        return tree


cdef class GuideTree:
    """A guide tree generated from several sequences.

    Guide trees are binary trees, stored as an array which contains the
    two children nodes for each node (or *-1* for leaves). Nodes can be
    iterated upon.

    """

    # --- Magic methods ------------------------------------------------------

    def __len__(self):
        return self._tree.raw().size()

    def __getitem__(self, size_t index):
        cdef GappedSequence gapped
        cdef node_t         node
        cdef ssize_t        index_ = index

        if index_ < 0:
            index_ += self._tree.raw().size()
        if index_ < 0 or index_ >= <ssize_t> self._tree.raw().size():
            raise IndexError(index)

        node = self._tree.raw()[index]
        return node

    # --- Properties ---------------------------------------------------------

    @property
    def names(self):
        """`list` of `bytes`: The name of the leaves in the guide tree.
        """
        return [ <bytes> self._names[i].id for i in range(self._names.size()) ]

    # --- Methods ------------------------------------------------------------

    cpdef bytes dumps(self):
        """Dump the tree in Newick format into a `bytes` object.

        Returns:
            `bytes`: The tree in Newick format, stored as an ASCII string.

        """
        cdef string       out
        cdef NewickParser nw

        with nogil:
            nw.store(self._names, self._tree.raw(), out)

        return <bytes> out

    cpdef ssize_t dump(self, object file) except -1:
        """Write the tree into a file in Newick format.

        Arguments:
            file (`str`, `bytes`, `os.PathLike` or file-like object): The
                path to a file, or a file-like object open in binary mode.

        Returns:
            `int`: The number of bytes written.

        """
        cdef string       out
        cdef NewickParser nw
        cdef object       mem
        cdef bytes        path = None

        # accept either a path or a file-like object
        if isinstance(file, (os.PathLike, str)):
            path = os.fsencode(file)
        elif isinstance(file, bytes):
            path = file
        else:
            path = None

        # dump the tree to a C++ string
        with nogil:
            nw.store(self._names, self._tree.raw(), out)

        # use a memoryview to avoid copy from the C++ string before writing
        mem = PyMemoryView_FromMemory(<char*> out.c_str(), out.size(), PyBUF_READ )

        # write the result to the file and return the number of bytes written
        if path is None:
            return file.write(mem)
        else:
            with open(path, "wb") as handle:
                return handle.write(mem)
