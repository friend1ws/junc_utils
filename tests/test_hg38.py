#! /usr/bin/env python

# Tests with the default settings (hg38, gencode) on small synthetic data (see make_hg38_synthetic_test_data.py)

import unittest
import os, gzip, tempfile, shutil, filecmp
import junc_utils

class TestHg38(unittest.TestCase):

    def setUp(self):
        self.parser = junc_utils.parser.create_parser()
        self.data_dir = os.path.dirname(os.path.abspath(__file__)) + "/data/hg38"
        self.tmp_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp_dir)


    def test_annotate(self):

        output_file = self.tmp_dir + "/test.annotate.tab"
        args = self.parser.parse_args(["annotate", self.data_dir + "/test.SJ.out.tab", output_file])
        args.func(args)

        self.assertTrue(filecmp.cmp(output_file, self.data_dir + "/test.annotate.tab", shallow=False))


    def test_associate(self):

        output_file = self.tmp_dir + "/test.associate.tab"
        args = self.parser.parse_args(["associate", self.data_dir + "/test.annotate.tab",
                                       self.data_dir + "/test.mutation.vcf", output_file])
        args.func(args)

        self.assertTrue(filecmp.cmp(output_file, self.data_dir + "/test.associate.tab", shallow=False))


    def test_associate_vcf_gz(self):

        mutation_file = self.tmp_dir + "/test.mutation.vcf.gz"
        with open(self.data_dir + "/test.mutation.vcf", 'rb') as hin, gzip.open(mutation_file, 'wb') as hout:
            shutil.copyfileobj(hin, hout)

        output_file = self.tmp_dir + "/test.associate.tab"
        args = self.parser.parse_args(["associate", self.data_dir + "/test.annotate.tab", mutation_file, output_file])
        args.func(args)

        self.assertTrue(filecmp.cmp(output_file, self.data_dir + "/test.associate.tab", shallow=False))


if __name__ == "__main__":
    unittest.main()
