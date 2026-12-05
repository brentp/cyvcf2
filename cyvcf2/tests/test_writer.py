from io import StringIO

from ..cyvcf2 import VCF, Writer

try:
    from pathlib import Path
except ImportError:
    from pathlib2 import Path  # python 2 backport


def test_copy_header_records(tmp_path):
    header = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    info = '##INFO=<ID=A,Number=1,Type=String,Description="With, comma",Source="example">'
    fmt = '##FORMAT=<ID=B,Number=1,Type=Integer,Description="A value">'
    source = tmp_path / "source.vcf"
    source.write_text(header.replace("#CHROM", f"{info}\n{fmt}\n#CHROM"))
    template = tmp_path / "template.vcf"
    template.write_text(header)
    output = tmp_path / "output.bcf"
    fields = [field for field in VCF(source).header_iter() if field.type in ("INFO", "FORMAT")]
    with VCF(template) as tmpl, Writer(output, tmpl) as writer:
        for field in fields:
            writer.add_to_header(field)

    with VCF(output) as merged:
        assert info in merged.raw_header
        assert fmt in merged.raw_header


class TestFileModeInference:
    def test_defaultModeWithVcfFname_returnsUncompressedVcf(self):
        fname = "test.vcf"
        mode = None

        actual = Writer._infer_file_mode(fname, mode)
        expected = "w"

        assert actual == expected

    def test_defaultModeWithBcfFname_returnsCompressedBcf(self):
        fname = "test.bcf"
        mode = None

        actual = Writer._infer_file_mode(fname, mode)
        expected = "wb"

        assert actual == expected

    def test_defaultModeWithBcfFnameAndUncompressedMode_returnsUncompressedBcf(self):
        fname = "test.bcf"
        mode = "wbu"

        actual = Writer._infer_file_mode(fname, mode)
        expected = mode

        assert actual == expected

    def test_defaultModeWithCompressedBcfFname_returnsCompressedBcf(self):
        fname = "test.bcf.gz"
        mode = None

        actual = Writer._infer_file_mode(fname, mode)
        expected = "wb"

        assert actual == expected

    def test_defaultModeWithCompressedVcfFname_returnsCompressedVcf(self):
        fname = "test.vcf.gz"
        mode = None

        actual = Writer._infer_file_mode(fname, mode)
        expected = "wz"

        assert actual == expected

    def test_defaultModeWithStdOut_returnsUncompressedVcf(self):
        fname = "-"
        mode = None

        actual = Writer._infer_file_mode(fname, mode)
        expected = "w"

        assert actual == expected

    def test_defaultModeWithNonVcfName_returnsUncompressedVcf(self):
        fname = "foo"
        mode = None

        actual = Writer._infer_file_mode(fname, mode)
        expected = "w"

        assert actual == expected

    def test_defaultModeWithIntFname_returnsUncompressedVcf(self):
        fname = 1
        mode = None

        actual = Writer._infer_file_mode(fname, mode)
        expected = "w"

        assert actual == expected

    def test_defaultModeWithHandle_returnsUncompressedVcf(self):
        fname = StringIO()
        mode = None

        actual = Writer._infer_file_mode(fname, mode)
        expected = "w"

        assert actual == expected

    def test_defaultModeWithPosixPath_returnsUncompressedVcf(self):
        fname = Path("test.vcf")
        mode = None

        actual = Writer._infer_file_mode(fname, mode)
        expected = "w"

        assert actual == expected

    def test_explicitMode_doesNotInferFromFname(self):
        fname = "test.vcf.gz"
        mode = "wb4"

        actual = Writer._infer_file_mode(fname, mode)
        expected = "wb4"

        assert actual == expected
