# (C) 2024, Tom Eulenfeld, MIT license
"""
Main IO functions, `~.main.read()`, `~.main.iter_()`, `~.main.write()`, `~.main.read_fts()`, `~.main.write_fts()`
"""

from contextlib import contextmanager
from functools import reduce, wraps
import glob
from importlib.resources import files
import inspect
import io
import itertools
import operator
import os.path
from pathlib import PurePath
import shutil
import sys
import tempfile
from urllib.parse import urlparse

from sugar.core.fts import FeatureList
from sugar.core.seq import BioBasket
from sugar._io.util import ARCHIVE_EXTS, EPS, FMTS_ALL


def _binary(module, what='seqs'):
    assert what in ('seqs', 'fts')
    prop = 'binary_fmt' if what == 'seqs' else 'binary_fmt_fts'
    return hasattr(module, prop) and getattr(module, prop)


@contextmanager
def _file_opener(f, mode='r', binary=False, encoding=None):
    if isinstance(f, str):
        if binary and 'b' not in mode:
            mode = mode + 'b'
        with open(f, mode=mode, encoding=encoding) as fh:
            yield fh
    else:
        # not a string - we assume a file-like object
        if not binary and isinstance(f, io.BufferedIOBase):
            f = _NonClosingTextIOWrapper(f, encoding=encoding)
        yield f


class _NonClosingTextIOWrapper(io.TextIOWrapper):
    def __del__(self):
        try:
            self.detach()
        except Exception:
            pass


def detect(fname, what='seqs', *, encoding=None, **kw):
    """
    Try to detect file format from contents

    :param what: ``'seqs'`` or ``'fts'``
    """
    assert what in ('seqs', 'fts')
    suf = '' if what == 'seqs' else '_fts'
    with _file_opener(fname, binary=True) as f:
        fpos = f.tell()
        for fmt in FMTS_ALL[what]:
            module = EPS[what][fmt].load()
            if hasattr(module, funcname := f'is{suf}_{fmt}'):
                if _binary(module, what) and not isinstance(f, io.BufferedIOBase):
                    continue
                if not _binary(module, what) and isinstance(f, io.BufferedIOBase):
                    f_text_or_binary = _NonClosingTextIOWrapper(f, encoding=encoding)
                else:
                    f_text_or_binary = f
                try:
                    if getattr(module, funcname)(f_text_or_binary, **kw):
                        return fmt
                except Exception:
                    pass
                finally:
                    f.seek(fpos)


def detect_ext(fname, what='seqs'):
    """
    Try to detect file format for writing from extension

    :param what: ``'seqs'`` or ``'fts'``
    """
    assert what in ('seqs', 'fts')
    suf = '' if what == 'seqs' else '_fts'
    try:
        _, ext = os.path.splitext(fname)
        ext = ext.removeprefix('.')
    except Exception:
        return
    for fmt in FMTS_ALL[what]:
        module = EPS[what][fmt].load()
        if hasattr(module, f'filename_extensions{suf}_{fmt}'):
            if ext in getattr(module, f'filename_extensions{suf}_{fmt}'):
                return fmt


_MAP_WHAT = {'seqs': 'sequence', 'fts': 'feature'}


def _detect_read_fmt_and_return_module(fname, fmt, what='seqs', **kw):
    assert what in ('seqs', 'fts')
    if fmt is None:
        fmt = detect(fname, what=what, **kw)
    if fmt is None:
        # decompressed data remembers its source, see _tag_source()
        source, comp = getattr(fname, '_sugar_source', (None, None))
        compinfo = f' ({comp} compressed)' if comp else ''
        with _file_opener(fname, mode='r', binary=True) as f:
            if len(f.read(1000).strip()) == 0:
                if isinstance(fname, str):
                    msg = f'Try to read empty file at {fname}'
                elif source:
                    msg = f'Try to read empty data from {source}{compinfo}'
                else:
                    msg = f'Try to read empty file-like object{compinfo}'
                raise IOError(msg)
        if isinstance(fname, str):
            where = f' for file {fname}'
        elif source:
            where = f' for {source}{compinfo}'
        else:
            where = compinfo
        msg = (f'{_MAP_WHAT[what].capitalize()} format cannot be auto-detected{where}. '
               f'Supported formats are: {", ".join(FMTS_ALL[what])}')
        if comp:
            msg += f". If this is a tar archive, use archive='{_TAR_COMPRESSIONS[comp]}'."
        raise IOError(msg)
    fmt = fmt.lower()
    try:
        module = EPS[what][fmt].load()
    except KeyError:
        raise ValueError(f'Unsupported {_MAP_WHAT[what]} format: {fmt}. '
                         f'Supported formats are: {", ".join(FMTS_ALL[what])}')
    return fmt, module


def _detect_write_fmt_and_return_module(fname, fmt, what='seqs'):
    assert what in ('seqs', 'fts')
    if fmt is None:
        fmt = detect_ext(fname, what)
    if fmt is None:
        msg = f'{_MAP_WHAT[what].capitalize()} format cannot be auto-detected from extension'
        raise IOError(msg)
    fmt = fmt.lower()
    try:
        module = EPS[what][fmt].load()
    except KeyError:
        raise ValueError(f'Unsupported {_MAP_WHAT[what]} format: {fmt}. '
                         f'Supported formats are: {", ".join(FMTS_ALL[what])}')
    return fmt, module


# single-file compressions, file extension -> module of standard library
_COMPRESSIONS = {'gz': 'gzip', 'bz2': 'bz2', 'xz': 'lzma'}
# magic bytes at the start of compressed files
_COMPRESSION_MAGIC = {'gz': b'\x1f\x8b', 'bz2': b'BZh', 'xz': b'\xfd7zXZ\x00'}


def _compression_module(comp):
    import importlib
    return importlib.import_module(_COMPRESSIONS[comp])


def _detect_compression(fname, archive):
    """Return single-file compression (gz, bz2, xz) or None"""
    if archive in _COMPRESSIONS:
        return archive
    if archive is None:
        for comp in _COMPRESSIONS:
            if fname.endswith('.' + comp):
                return comp


# tar archive format names of shutil for the single-file compressions
_TAR_COMPRESSIONS = {'gz': 'gztar', 'bz2': 'bztar', 'xz': 'xztar'}


def _tag_source(f, source, comp):
    """
    Remember source (e.g. "file x.gz", "stdin") and compression of decompressed data

    Used for more helpful error messages, if the format cannot be detected.
    """
    f._sugar_source = (source, comp)
    return f


def _compression_from_magic(start):
    """Detect single-file compression (gz, bz2, xz) from first bytes of data"""
    if start.startswith(_COMPRESSION_MAGIC['gz']):
        return 'gz'
    if start.startswith(_COMPRESSION_MAGIC['xz']):
        return 'xz'
    # BZh, block size 1-9, block magic or end of stream magic (empty file)
    if (len(start) >= 10 and start.startswith(_COMPRESSION_MAGIC['bz2']) and
            start[3] in b'123456789' and
            start[4:10] in (b'1AY&SY', b'\x17rE8P\x90')):
        return 'bz2'


def _detect_compression_with_data(fname, archive, start):
    """Detect compression from archive parameter, file name or content"""
    comp = _detect_compression(fname, archive)
    if comp is None and archive is None:
        comp = _compression_from_magic(start)
    return comp


def _read_start(fname, n=10):
    """Return first bytes of file or b'' if the file cannot be read"""
    try:
        with open(fname, 'rb') as f:
            return f.read(n)
    except OSError:
        return b''


def _archive_exts_write():
    """
    Return list of (extension, archive format) tuples for writing archives

    Includes single-file compressions.
    The list is sorted by length of the extension, longer extensions first,
    so that .tar.gz is checked before .gz.
    """
    writable = {name for name, _ in shutil.get_archive_formats()}
    exts = [(ext, name) for name, exts, _ in shutil.get_unpack_formats()
            if name in writable for ext in exts]
    exts.extend(('.' + comp, comp) for comp in _COMPRESSIONS)
    return sorted(exts, key=lambda x: -len(x[0]))


def _resolve_archive(writer):
    @wraps(writer)
    def new_writer(objs, fname, *args, archive=None, **kw):
        if isinstance(fname, PurePath):
            fname = str(fname)
        elif archive is not None and not isinstance(fname, str):
            msg = 'archive option is only allowed for file names, not file-like objects'
            raise ValueError(msg)
        target = None  # requested file name of the archive
        if isinstance(fname, str):
            if archive is not False:
                for ext, archive2 in _archive_exts_write():
                    if fname.endswith(ext):
                        if isinstance(archive, str) and archive != archive2:
                            from warnings import warn
                            warn('Archive parameter and file name indicate different type, '
                                 f'use {archive} over {archive2}')
                        else:
                            archive = archive2
                            target = fname
                        fname = fname.removesuffix(ext)
                        break
            if archive is True:
                archive = 'zip'
        if archive is None or archive is False:
            return writer(objs, fname, *args, **kw)
        append = 'a' in kw.get('mode', 'w')
        if archive in _COMPRESSIONS:
            if target is None:
                target = fname + '.' + archive
            if append and os.path.exists(target) and os.path.getsize(target) > 0:
                # appending a plain file with a compressed block makes it unreadable
                magic = _COMPRESSION_MAGIC[archive]
                with open(target, 'rb') as f:
                    if f.read(len(magic)) != magic:
                        raise ValueError(f'Cannot append to {target}, the existing '
                                         f'file is not {archive} compressed')
            module = _compression_module(archive)
            with tempfile.TemporaryDirectory() as tmpdir:
                tmpfname = os.path.join(tmpdir, os.path.basename(fname))
                writer(objs, tmpfname, *args, **kw)
                # in append mode the new data is added as an additional
                # compressed block, readers decompress all blocks
                with (open(tmpfname, 'rb') as fin,
                      module.open(target, 'ab' if append else 'wb') as fout):
                    shutil.copyfileobj(fin, fout)
        elif append:
            raise ValueError('Appending (mode="a") is not supported for archives, '
                             'only for single compressed files (gz, bz2, xz)')
        else:
            with tempfile.TemporaryDirectory() as tmpdir:
                tmpfname = os.path.join(tmpdir, os.path.basename(fname))
                writer(objs, tmpfname, *args, **kw)
                created = shutil.make_archive(fname, archive, tmpdir)
            # make_archive uses the default extension, e.g. .tar.gz for .tgz
            if target is not None and os.path.abspath(created) != os.path.abspath(target):
                os.replace(created, target)
    return new_writer


def _allow_to_str(writer):
    @wraps(writer)
    def new_writer(objs, fname=None, fmt=None, **kw):
        if fname is None:
            if fmt is None:
                raise ValueError('Output format can only be detected from extension. Specify fname or fmt.')
            out = io.StringIO()
            writer(objs, out, fmt=fmt, **kw)
            return out.getvalue()
        else:
            return writer(objs, fname=fname, fmt=fmt, **kw)
    return new_writer


def _call_in_context(is_gen, cm_factory, func):
    """
    Call func(resource) while the context manager from cm_factory is open

    For generator functions (iter_), the context is kept open
    until the iteration finished, otherwise it is closed directly.
    """
    if is_gen:
        def gen():
            with cm_factory() as resource:
                yield from func(resource)
        return gen()
    with cm_factory() as resource:
        return func(resource)


def _resolve_fname(example_fname='!data/example.gb'):
    """
    Decorator, takes filename as string and resolves the filename

    Can also deal with online resources, glob expressions,
    BytesIO and TextIO objects are just passed through.
    If no filename is specified, the decorated function reads
    the ``example_fname`` file.
    """
    def wrapper(reader):
        is_gen = inspect.isgeneratorfunction(reader)

        @wraps(reader)
        def new_reader(fname=None, *args, archive=None, **kw):
            # if isinstance(fname, io.StringIO):
            #     msg = 'fname must be string, Path object or io.BytesIO object'
            #     raise ValueError(msg)
            if isinstance(fname, bytes):
                msg = ('The read function cannot take a bytes object, '
                       'but you can wrap it in an instance of io.BytesIO.')
                raise ValueError(msg)
            if fname is None:  # load example file
                fname = example_fname
            elif isinstance(fname, PurePath):  # convert Path object to string
                fname = str(fname)
            if not isinstance(fname, str):  # it is a file-like object, pass through
                fl = fname
                if (archive is not False and isinstance(fl, (io.BufferedIOBase, io.RawIOBase))
                        and fl.seekable()):
                    pos = fl.tell()
                    start = fl.read(10)
                    fl.seek(pos)
                    if comp := _detect_compression_with_data('', archive, start):
                        # decompress on the fly while reading
                        module = _compression_module(comp)
                        return _call_in_context(
                            is_gen, lambda: _tag_source(module.open(fl), None, comp),
                            lambda f: reader(f, *args, **kw))
            else:  # it's a string
                if fname.startswith('!data/'):  # files from example folder
                    fname = fname.removeprefix('!data/')
                    fname = str(files('sugar.tests.data').joinpath(fname))
                if fname == '-':  # pipe from stdin
                    data = sys.stdin.buffer.read()
                    if archive is not False and (
                            comp := _detect_compression_with_data('', archive, data[:10])):
                        data = _compression_module(comp).decompress(data)
                        fl = _tag_source(io.BytesIO(data), 'stdin', comp)
                    else:
                        fl = io.BytesIO(data)
                elif '://' in fname[:10]:  # it's a urL
                    import requests
                    r = requests.get(fname)
                    r.raise_for_status()
                    bname = os.path.basename(urlparse(fname).path)
                    if archive is not False and (
                            archive is not None and archive not in _COMPRESSIONS or any(
                            bname.endswith('.' + ext) for ext in ARCHIVE_EXTS)):
                        # download archive and run function again
                        @contextmanager
                        def downloaded():
                            with tempfile.TemporaryDirectory() as tmpdir:
                                tmpfname = os.path.join(tmpdir, bname or 'download')
                                with open(tmpfname, 'wb') as f:
                                    f.write(r.content)
                                yield tmpfname
                        return _call_in_context(
                            is_gen, downloaded,
                            lambda tmpfname: new_reader(tmpfname, *args, archive=archive, **kw))
                    elif comp := _detect_compression_with_data(bname, archive, r.content[:10]):
                        # decompress download
                        fl = _tag_source(io.BytesIO(_compression_module(comp).decompress(r.content)),
                                         f'URL {fname}', comp)
                    else:
                        # fl = io.StringIO(r.text)  # download is just data
                        fl = io.BytesIO(r.content)  # download is just data
                elif glob.has_magic(fname):  # it's a glob expression
                    fnames = sorted(glob.glob(fname, recursive=True))
                    if not fnames:
                        raise IOError(f'No file matching glob pattern {fname}')
                    # run function with all individual files
                    objs = [new_reader(fname, *args, archive=archive, **kw) for fname in fnames]
                    if isinstance(objs[0], (BioBasket, FeatureList)):  # read or read_fts was wrapped
                        return reduce(operator.add, objs)
                    else:  # iter_ was wrapped
                        return reduce(itertools.chain, objs)
                elif archive is not False and (
                        archive is not None and archive not in _COMPRESSIONS or any(
                        fname.endswith('.' + ext) for ext in ARCHIVE_EXTS)):
                    # unpack archive and run again with glob expr
                    if archive is True:
                        archive = None
                    @contextmanager
                    def unpacked():
                        with tempfile.TemporaryDirectory() as tmpdir:
                            shutil.unpack_archive(fname, tmpdir, archive)
                            yield os.path.join(tmpdir, '**/*.*')
                    return _call_in_context(
                        is_gen, unpacked,
                        lambda globexpr: new_reader(globexpr, *args, **kw))
                elif comp := _detect_compression_with_data(
                        fname, archive, _read_start(fname) if archive is None else b''):
                        # decompress file
                    # decompress on the fly while reading
                    module = _compression_module(comp)
                    return _call_in_context(
                        is_gen, lambda: _tag_source(module.open(fname), f'file {fname}', comp),
                        lambda f: reader(f, *args, **kw))
                else:  # fname is just a simple filename, nothing to see, go further
                    fl = fname
            return reader(fl, *args, **kw)
        return new_reader
    return wrapper


@_resolve_fname()
def iter_(fname, fmt=None, *, mode='r', encoding=None, **kw):
    """
    Iterate over a file and yield `.BioSeq` objects of each sequence

    See `read()` function.

    .. rubric:: Example:

    >>> from sugar import iter_
    >>> for seq in iter_():  # use the example file
    ...     print(f'GC content of seq {seq.id} is {100*seq.gc:.0f}%.')
    GC content of seq AB047639 is 58%.
    GC content of seq AB677533 is 57%.

    .. note::
        Calling ``iter_()`` without the ``fname`` argument returns an example sequences iterator.
    """
    fmt, module = _detect_read_fmt_and_return_module(fname, fmt, 'seqs', encoding=encoding, **kw)
    with _file_opener(fname, mode=mode, binary=_binary(module), encoding=encoding) as f:
        if hasattr(module, funcname := f'iter_{fmt}'):
            seqs = getattr(module, funcname)(f, **kw)
            for seq in seqs:
                seq.meta._fmt = fmt
                yield seq
            return
        elif hasattr(module, funcname := f'read_{fmt}'):
            seqs = getattr(module, funcname)(f, **kw)
        else:
            raise RuntimeError(f'No read support for format {fmt}')
    for seq in seqs:
        seq.meta._fmt = fmt
        yield seq


@_resolve_fname()
def read(fname, fmt=None, *, mode='r', encoding=None, **kw):
    """
    Read a file or file-like object with sequences into `.BioBasket`

    :param fname: filename, can also be a glob expression,
        a web resource,
        an archive, a compressed file (gz, bz2, xz),
        or a file-like object (e.g. `~io.BytesIO`, `~io.StringIO`).
    :param fmt: format of the file (default: auto-detect from content)
    :param mode: mode for opening the file, change this only if you know what
        you do
    :param encoding: encoding of the file
    :param archive: Explicitly request reading an archive or compressed file,
       type may be specified, e.g. ``'zip'``, ``'gztar'``, ``'gz'``, ``'bz2'``, ``'xz'``
       (default: auto-detect from file extension),
       use ``archive=False`` to read the file as it is

    All other kwargs are passed to the underlying reader routine.

    The following formats are supported, for documentation of supported kwargs
    follow the provided links.

    {format_table}

    .. rubric:: Example:

    >>> from sugar import read
    >>> seqs = read('crazy_virus.fasta', 'fasta')  # read a local file, the fmt is optionally  # doctest: +SKIP
    >>> seqs = read()  # load example file
    >>> print(seqs)  # doctest: +SKIP
    2 seqs in basket
    AB047639  9678  ACCTGCCCCTAATAGGGGCGACACTCCGCCATGAATCACTCCCCTGTGA...  GC:58.26%
    AB677533  9471  GCCCGCCCCCTGATGGGGGCGACACTCCGCCATGAATCACTCCCCTGTG...  GC:57.46%
      customize output with BioBasket.tostr() method

    >>> url = 'https://raw.githubusercontent.com/rnajena/sugar/master/sugar/tests/data/io_test.zip'
    >>> seqs = read(url)  # load an archive from the web  # doctest: +SKIP
    >>> print(seqs)  # doctest: +SKIP
    5 seqs in basket
    MCHU         150  MADQLTEEQIAEFKEAFSLFDKDGDGTITTKELGTVMRSLGQNPTEA...
    AAD44166.1   284  LCLYTHIGRNIYYGSYLYSETWNTGIMLLLITMATAFMGYVLPWGQM...
    BTBSCRYR     620  TGCACCAAACATGTCTAAAGCTGGAACCAAAATTACTTTCTTTGAAG...  GC:52.58%
    AB047639    9678  ACCTGCCCCTAATAGGGGCGACACTCCGCCATGAATCACTCCCCTGT...  GC:58.26%
    AB677533    9471  GCCCGCCCCCTGATGGGGGCGACACTCCGCCATGAATCACTCCCCTG...  GC:57.46%
      customize output with BioBasket.tostr() method

    .. note::
        Calling ``read()`` without the ``fname`` argument returns an example sequences object.
    """
    fmt, module = _detect_read_fmt_and_return_module(fname, fmt, 'seqs', encoding=encoding, **kw)
    with _file_opener(fname, mode=mode, binary=_binary(module), encoding=encoding) as f:
        if hasattr(module, funcname := f'read_{fmt}'):
            seqs = getattr(module, funcname)(f, **kw)
        elif hasattr(module, funcname := f'iter_{fmt}'):
            seqs = list(getattr(module, funcname)(f, **kw))
        else:
            raise RuntimeError(f'No read support for format {fmt}')
    seqs = BioBasket(seqs)
    for seq in seqs:
        seq.meta._fmt = fmt
    return seqs


@_resolve_fname(example_fname='!data/fts_example.gff')
def read_fts(fname, fmt=None, *, mode='r', encoding=None, **kw):
    """
    Read a file or file-like object with features into `.FeatureList`

    :param fname: Filename, can also be a glob expression,
        a web resource,
        an archive, a compressed file (gz, bz2, xz),
        or a file-like object (e.g. `~io.BytesIO`, `~io.StringIO`)

    :param fmt: format of the file (default: auto-detect from content)
    :param mode: mode for opening the file, change this only if you know what
        you do
    :param encoding: encoding of the file
    :param archive: Explicitly request reading an archive or compressed file,
       type may be specified, e.g. ``'zip'``, ``'gztar'``, ``'gz'``, ``'bz2'``, ``'xz'``
       (default: auto-detect from file extension),
       use ``archive=False`` to read the file as it is

    All other kwargs are passed to the underlying reader routine.



    The following formats are supported, for documentation of supported kwargs
    follow the provided links.

    {format_table}

    .. note::
        Calling ``read_fts()`` without the ``fname`` argument returns an example features object.
    """
    fmt, module = _detect_read_fmt_and_return_module(fname, fmt, 'fts', encoding=encoding, **kw)
    with _file_opener(fname, mode=mode, binary=_binary(module, 'fts'), encoding=encoding) as f:
        if hasattr(module, funcname := f'read_fts_{fmt}'):
            fts = getattr(module, funcname)(f, **kw)
        else:
            raise RuntimeError(f'No fts read support for format {fmt}')
    for ft in fts:
        ft.meta._fmt = fmt
    return FeatureList(fts)


@_resolve_archive
@_allow_to_str
def write(seqs, fname, fmt=None, *, mode='w', encoding=None, **kw):
    """
    Write sequences to file, use it via `.BioBasket.write()` or `.BioSeq.write()`

    :param seqs: BioBasket object
    :param fname: filename or file-like object
    :param fmt: format of the file (default: auto-detect from file extension)
    :param mode: mode for opening the file, change this only if you know what
        you do, you may use ``mode='a'`` for appending to an existing file, but
        this will only work with compatible formats (i.e. FASTA)
    :param encoding: encoding of the file
    :param archive: Explicitly request writing an archive or compressed file,
        type may be specified, e.g. ``'zip'``, ``'gztar'``, ``'gz'``, ``'bz2'``, ``'xz'``
        (default: auto-detect from file extension),
        use ``archive=False`` to write a plain file

    All other kwargs are passed to the underlying writer routine.

    The following formats are supported, for documentation of supported kwargs
    follow the provided links.

    {format_table}
    """
    fmt, module = _detect_write_fmt_and_return_module(fname, fmt, 'seqs')
    with _file_opener(fname, mode=mode, binary=_binary(module), encoding=encoding) as f:
        if hasattr(module, funcname := f'append_{fmt}') and 'a' in mode:
            for seq in seqs:
                getattr(module, funcname)(seq, f, **kw)
        elif hasattr(module, funcname := f'write_{fmt}'):
            getattr(module, funcname)(seqs, f, **kw)
        elif hasattr(module, funcname := f'append_{fmt}') and 'w' in mode:
            for seq in seqs:
                getattr(module, funcname)(seq, f, **kw)
        else:
            raise RuntimeError(f'No write support for format {fmt}')


@_resolve_archive
@_allow_to_str
def write_fts(fts, fname=None, fmt=None, *, mode='w', encoding=None, **kw):
    """
    Write features to file, use it via `.FeatureList.write()` or `.Feature.write()`

    :param fts: FeatureList object
    :param fname: filename or file-like object
    :param fmt: format of the file (default: auto-detect from file extension)
    :param mode: mode for opening the file, change this only if you know what
        you do
    :param encoding: encoding of the file
    :param archive: Explicitly request writing an archive or compressed file,
        type may be specified, e.g. ``'zip'``, ``'gztar'``, ``'gz'``, ``'bz2'``, ``'xz'``
        (default: auto-detect from file extension),
        use ``archive=False`` to write a plain file

    All other kwargs are passed to the underlying writer routine.

    The following formats are supported, for documentation of supported kwargs
    follow the provided links.

    {format_table}
    """
    fmt, module = _detect_write_fmt_and_return_module(fname, fmt, 'fts')
    with _file_opener(fname, mode=mode, binary=_binary(module, 'fts'), encoding=encoding) as f:
        if hasattr(module, 'binary_fmt_fts') and module.binary_fmt_fts and 'b' not in mode:
            mode = 'b' + mode
        if hasattr(module, funcname := f'write_fts_{fmt}'):
            getattr(module, funcname)(fts, f, **kw)
        else:
            raise RuntimeError(f'No fts write support for format {fmt}')
