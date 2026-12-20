# (C) 2024, Tom Eulenfeld, MIT license

import glob
from importlib.resources import files
import io
from io import BytesIO, StringIO
import os.path
import tempfile

import pytest
import sugar
from sugar import read, iter_, read_fts
from sugar._io.main import detect, detect_ext
from sugar.tests.util import tempfilename


GLOBEXPR = str(files('sugar.tests.data').joinpath('example*.*'))
GLOBEXPR_FTS = str(files('sugar.tests.data').joinpath('fts_example*.*'))
FNAMES = glob.glob(GLOBEXPR)
FNAMES_FTS = glob.glob(GLOBEXPR_FTS)
# formats with read and write support in sugar._io module
TESTIOFMTS = ('fasta', 'sjson', 'stockholm')


def test_detect():
    for fname in FNAMES:
        assert (detect(fname) == detect_ext(fname) != None) or detect_ext(fname) is None


def test_detect_fts():
    for fname in FNAMES_FTS:
        assert (detect(fname, 'fts') == detect_ext(fname, 'fts') != None) or detect_ext(fname, 'fts') is None


def test_read_fts():
    for fname in FNAMES_FTS:
        try:
            fts = read_fts(fname)
        except ImportError:  # ignore pandas ImportError for csv and tsv
            continue
        assert isinstance(fts, sugar.FeatureList)
        assert len(fts) > 0



def test_read():
    for fname in FNAMES:
        seqs = read(fname)
        assert isinstance(seqs, sugar.BioBasket)
        assert len(seqs) > 0


def test_iter():
    for fname in FNAMES:
        for seq in iter_(fname):
            assert isinstance(seq, sugar.BioSeq)
            assert len(seq) > 0


def test_io_file():
    seqs = read()
    for fmt in TESTIOFMTS:
        with tempfilename() as fname:
            seqs.write(fname, fmt)
            # test read
            seqs2 = read(fname)
            assert isinstance(seqs2, sugar.BioBasket)
            for seq2, seq1 in zip(seqs2, seqs):
                assert str(seq2) == str(seq1)
            # test iter_
            for seq2, seq1 in zip(iter_(fname), seqs):
                assert str(seq2) == str(seq1)


def test_write_fmtstr_seq():
    seqs = read()
    with tempfilename() as fname:
        seqs[0].write(fname, 'fasta')
        seqs2 = read(fname)
        assert str(seqs2[0]) == str(seqs[0])
    s = seqs[0].tofmtstr('fasta')
    seqs2 = seqs.fromfmtstr(s)
    assert str(seqs2[0]) == str(seqs[0])


def test_io_fmtstr():
    seqs = read()
    for fmt in TESTIOFMTS:
        s = seqs.tofmtstr(fmt)
        # test read via fromfmtstr
        seqs2 = seqs.fromfmtstr(s)

        # seqs2 = read(fh)
        assert isinstance(seqs2, sugar.BioBasket)
        for seq2, seq1 in zip(seqs2, seqs):
            assert str(seq2) == str(seq1)
        # test iter_
        fh = StringIO(s)
        for seq2, seq1 in zip(iter_(fh), seqs):
            assert str(seq2) == str(seq1)


def test_read_glob():
    seqs = read(GLOBEXPR)
    assert isinstance(seqs, sugar.BioBasket)
    assert len(seqs) >= 2
    for seq in iter_(GLOBEXPR):
        assert isinstance(seq, sugar.BioSeq)


def test_uncompress():
    assert read('!data/io_test.gz', archive='gz') == read()
    assert read('!data/io_test.gz') == read()


def test_archive():
    assert read()[0] in read('!data/io_test.zip')


def test_iter_archive():
    # temporary directory must exist until iteration is finished
    seqs = read('!data/io_test.zip')
    assert list(iter_('!data/io_test.zip')) == list(seqs)
    for archive in ('zip', 'tar'):
        with tempfile.TemporaryDirectory() as tmpdir:
            fname = os.path.join(tmpdir, 'test.fasta')
            read().write(fname, archive=archive)
            fname = fname + '.' + archive
            assert list(iter_(fname)) == list(read(fname))
            # stop iteration early
            for seq in iter_(fname):
                break
            assert isinstance(seq, sugar.BioSeq)


def test_iter_uncompress():
    assert list(iter_('!data/io_test.gz')) == list(read())
    assert list(iter_('!data/io_test.gz', archive='gz')) == list(read())


def test_write_archive():
    with tempfile.TemporaryDirectory() as tmpdir:
        fname = os.path.join(tmpdir, 'test.fasta')
        seqs = read()
        seqs.write(fname, archive='zip')
        seqs2 = read(fname + '.zip')
        assert len(seqs) == len(seqs2)
        assert str(seqs[0]) == str(seqs2[0])
        seqs.write(fname + '.gff', 'GFF', archive=True)
        seqs.write(fname + '.zip')


@pytest.mark.parametrize('ext,magic', [
    ('.zip', b'PK'), ('.tar', None),
    ('.tar.gz', b'\x1f\x8b'), ('.tgz', b'\x1f\x8b'),
    ('.tar.bz2', b'BZh'), ('.tbz2', b'BZh'),
    ('.tar.xz', b'\xfd7zXZ'), ('.txz', b'\xfd7zXZ'),
    ('.gz', b'\x1f\x8b'), ('.bz2', b'BZh'), ('.xz', b'\xfd7zXZ')])
def test_write_archive_extensions(ext, magic):
    import tarfile
    seqs = read()
    with tempfile.TemporaryDirectory() as tmpdir:
        fname = os.path.join(tmpdir, 'test.fasta' + ext)
        seqs.write(fname)
        # archive is written with exactly the requested file name
        assert os.listdir(tmpdir) == ['test.fasta' + ext]
        with open(fname, 'rb') as f:
            start = f.read(6)
        if magic is None:
            assert tarfile.is_tarfile(fname)
        else:
            assert start.startswith(magic)
        seqs2 = read(fname)
        assert [str(seq) for seq in seqs2] == [str(seq) for seq in seqs]
        assert [str(seq) for seq in iter_(fname)] == [str(seq) for seq in seqs]


@pytest.mark.parametrize('comp', ['gz', 'bz2', 'xz'])
def test_compression_explicit(comp):
    # compression given by archive parameter, not by file extension
    seqs = read()
    with tempfile.TemporaryDirectory() as tmpdir:
        fname = os.path.join(tmpdir, 'test.fasta')
        seqs.write(fname, archive=comp)
        assert os.listdir(tmpdir) == ['test.fasta.' + comp]
        fname2 = os.path.join(tmpdir, 'test')
        os.rename(fname + '.' + comp, fname2)
        seqs2 = read(fname2, archive=comp)
        assert [str(seq) for seq in seqs2] == [str(seq) for seq in seqs]
        fts = read_fts()
        fts.write(fname + '.gff.' + comp)
        assert len(read_fts(fname + '.gff.' + comp)) == len(fts)


@pytest.mark.parametrize('comp', ['gz', 'bz2', 'xz'])
def test_download_compressed(monkeypatch, comp):
    # offline test, replace requests.get by a stub returning compressed data
    import importlib
    requests = pytest.importorskip('requests')
    module = importlib.import_module({'gz': 'gzip', 'bz2': 'bz2', 'xz': 'lzma'}[comp])
    seqs = read()
    content = module.compress(seqs.tofmtstr('fasta').encode())
    class Response:
        def __init__(self):
            self.content = content
        def raise_for_status(self):
            pass
    monkeypatch.setattr(requests, 'get', lambda url: Response())
    seqs2 = read(f'https://example.org/data/test.fasta.{comp}')
    assert [str(seq) for seq in seqs2] == [str(seq) for seq in seqs]


@pytest.mark.parametrize('comp', ['gz', 'bz2', 'xz'])
def test_compression_append(comp):
    seqs = read()
    ids = [seq.id for seq in seqs]
    with tempfile.TemporaryDirectory() as tmpdir:
        fname = os.path.join(tmpdir, 'test.fasta.' + comp)
        # append to a not yet existing file
        seqs[:1].write(fname, mode='a')
        seqs[1:].write(fname, mode='a')
        seqs[:1].write(fname, mode='a')
        assert [seq.id for seq in read(fname)] == ids + ids[:1]
        assert [seq.id for seq in iter_(fname)] == ids + ids[:1]
        # mode='w' still overwrites the file
        seqs.write(fname)
        assert [seq.id for seq in read(fname)] == ids


def test_compression_append_to_plain_file():
    seqs = read()
    with tempfile.TemporaryDirectory() as tmpdir:
        fname = os.path.join(tmpdir, 'test.fasta.gz')
        seqs.write(fname, 'fasta', archive=False)
        size = os.path.getsize(fname)
        with pytest.raises(ValueError, match='not gz compressed'):
            seqs.write(fname, mode='a')
        assert os.path.getsize(fname) == size


@pytest.mark.parametrize('ext', ['.zip', '.tar', '.tar.gz'])
def test_archive_append_not_supported(ext):
    seqs = read()
    with tempfile.TemporaryDirectory() as tmpdir:
        fname = os.path.join(tmpdir, 'test.fasta' + ext)
        seqs.write(fname)
        size = os.path.getsize(fname)
        with pytest.raises(ValueError, match='not supported for archives'):
            seqs.write(fname, mode='a')
        assert os.path.getsize(fname) == size


@pytest.mark.parametrize('comp', ['gz', 'bz2', 'xz'])
def test_compression_detect_from_content(monkeypatch, tmp_path, comp):
    # compressed data without file extension: file, file-like object,
    # stdin and URL
    import importlib, sys
    module = importlib.import_module({'gz': 'gzip', 'bz2': 'bz2', 'xz': 'lzma'}[comp])
    seqs = read()
    expected = [str(seq) for seq in seqs]
    content = module.compress(seqs.tofmtstr('fasta').encode())
    fname = tmp_path / 'noext'
    fname.write_bytes(content)
    assert [str(seq) for seq in read(fname)] == expected
    assert [str(seq) for seq in iter_(fname)] == expected
    assert [str(seq) for seq in read(BytesIO(content))] == expected
    assert [str(seq) for seq in iter_(BytesIO(content))] == expected
    # stdin
    monkeypatch.setattr(sys, 'stdin', io.TextIOWrapper(BytesIO(content)))
    assert [str(seq) for seq in read('-')] == expected
    # URL without file extension
    requests = pytest.importorskip('requests')
    class Response:
        def __init__(self):
            self.content = content
        def raise_for_status(self):
            pass
    monkeypatch.setattr(requests, 'get', lambda url: Response())
    assert [str(seq) for seq in read('https://example.org/download?id=1')] == expected
    # detection is turned off with archive=False
    with pytest.raises(IOError, match='cannot be auto-detected'):
        read(fname, archive=False)


def test_compression_magic_no_false_positive():
    from sugar._io.main import _compression_from_magic
    # none of the example files is detected as compressed
    assert len(FNAMES + FNAMES_FTS) > 10
    for fname in FNAMES + FNAMES_FTS:
        with open(fname, 'rb') as f:
            assert _compression_from_magic(f.read(10)) is None, fname
    assert _compression_from_magic(b'BZh9 hello world') is None
    assert _compression_from_magic(b'') is None


def test_compression_error_message(monkeypatch, tmp_path):
    # file name and compression are part of the error message,
    # with hint for tar archives
    import gzip, sys
    fname = str(tmp_path / 'test.fasta.tar.bz2')
    read().write(fname)
    fname2 = str(tmp_path / 'data.bz2')  # tar archive with misleading name
    os.rename(fname, fname2)
    msg = (f'Sequence format cannot be auto-detected for file {fname2} (bz2 compressed). '
           'Supported formats are: ')
    hint = ". If this is a tar archive, use archive='bztar'."
    for func in (read, lambda fname: list(iter_(fname))):
        with pytest.raises(IOError) as excinfo:
            func(fname2)
        assert str(excinfo.value).startswith(msg)
        assert str(excinfo.value).endswith(hint)
    assert len(read(fname2, archive='bztar')) == len(read())
    content = gzip.compress(b'crazy unknown format\n')
    with pytest.raises(IOError, match=r'auto-detected \(gz compressed\)'):
        read(BytesIO(content))
    monkeypatch.setattr(sys, 'stdin', io.TextIOWrapper(BytesIO(content)))
    with pytest.raises(IOError, match=r'auto-detected for stdin \(gz compressed\)'):
        read('-')
    fname3 = tmp_path / 'empty.gz'
    fname3.write_bytes(gzip.compress(b'  \n'))
    with pytest.raises(IOError, match=r'empty data from file .*empty.gz \(gz compressed\)'):
        read(fname3)


def test_archive_false():
    # write and read plain files, even if the file name indicates an archive
    seqs = read()
    expected = [str(seq) for seq in seqs]
    with tempfile.TemporaryDirectory() as tmpdir:
        for name in ('test.fasta.zip', 'test.fasta.tar.gz', 'test.fasta.gz'):
            fname = os.path.join(tmpdir, name)
            seqs.write(fname, 'fasta', archive=False)
            with open(fname) as f:
                assert f.read().startswith('>')
            seqs2 = read(fname, archive=False)
            assert [str(seq) for seq in seqs2] == expected
            assert [str(seq) for seq in iter_(fname, archive=False)] == expected


@pytest.mark.webtest
def test_download():
    url = 'https://raw.githubusercontent.com/rnajena/sugar/master/src/sugar/tests/data/example.gb'
    assert read(url) == read()


@pytest.mark.webtest
def test_download_uncompress():
    url = 'https://raw.githubusercontent.com/rnajena/sugar/master/src/sugar/tests/data/io_test.gz'
    assert read(url) == read()


def test_download_archive_no_temp_files_left(monkeypatch, tmp_path):
    # offline test, replace requests.get by a stub returning a zip archive
    requests = pytest.importorskip('requests')
    zipfile = str(files('sugar.tests.data').joinpath('io_test.zip'))
    with open(zipfile, 'rb') as f:
        content = f.read()
    class Response:
        def __init__(self):
            self.content = content
        def raise_for_status(self):
            pass
    monkeypatch.setattr(requests, 'get', lambda url: Response())
    tmpdir = tmp_path / 'tmp'
    tmpdir.mkdir()
    monkeypatch.setattr(tempfile, 'tempdir', str(tmpdir))
    url = 'https://example.org/data/io_test.zip'
    seqs = read(url)
    assert read()[0] in seqs
    assert list(tmpdir.iterdir()) == []
    assert list(iter_(url)) == list(seqs)
    assert list(tmpdir.iterdir()) == []


@pytest.mark.webtest
def test_download_zip():
    url = 'https://raw.githubusercontent.com/rnajena/sugar/master/src/sugar/tests/data/io_test.zip'
    assert read()[0] in read(url)


def test_empty_file():
    with tempfilename() as fname:
        with open(fname, 'wb') as f:
            f.write(b'   \n')
        with pytest.raises(match='empty file'):
            read(fname)
        with pytest.raises(match='empty file'):
            read_fts(fname)
        with pytest.raises(match='empty file'):
            for _ in iter_(fname):
                pass


def test_unknown_format_detected():
    with tempfilename() as fname:
        with open(fname, 'wb') as f:
            f.write(b'crazy unknown format\n')
        with pytest.raises(match='cannot be auto-detected'):
            read(fname)
        with pytest.raises(match='cannot be auto-detected'):
            read_fts(fname)
        with pytest.raises(IOError) as excinfo:
            read(fname)
        msg = str(excinfo.value)
        assert msg.startswith(f'Sequence format cannot be auto-detected for file {fname}. ')
        assert 'Supported formats are: ' in msg and 'fasta' in msg
        with pytest.raises(IOError) as excinfo:
            read_fts(BytesIO(b'crazy unknown format\n'))
        msg = str(excinfo.value)
        assert msg.startswith('Feature format cannot be auto-detected. Supported formats are: ')
        with pytest.raises(match='cannot be auto-detected'):
            for _ in iter_(fname):
                pass


def test_unknown_format_specified():
    with tempfilename() as fname:
        with open(fname, 'wb') as f:
            f.write(b'crazy unknown format\n')
        with pytest.raises(match='Unsupported sequence format'):
            read(fname, 'crazyfmt')
        with pytest.raises(match='Unsupported feature format'):
            read_fts(fname, 'crazyfmt')
        with pytest.raises(match='Unsupported sequence format'):
            for _ in iter_(fname, 'crazyfmt'):
                pass


def test_unkown_write_format():
    seqs = read()
    with tempfilename() as fname:
        with pytest.raises(match='Unsupported sequence format'):
            seqs.write(fname, 'crazyfmt')
    fts = read_fts()
    with tempfilename() as fname:
        with pytest.raises(match='Unsupported feature format'):
            fts.write(fname, 'crazyfmt')


def test_write_to_str():
    seqs = read()
    fasta = seqs.write(fmt='fasta')
    assert isinstance(fasta, str)
    assert '>' in fasta
    with pytest.raises(match='Specify fname or fmt'):
        seqs.write()
    fts = read_fts()
    gff = fts.write(fmt='gff')
    assert isinstance(gff, str)
    assert 'gff-version' in gff
    with pytest.raises(match='Specify fname or fmt'):
        fts.write()
