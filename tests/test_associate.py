#! /usr/bin/env python

import unittest
import os, tempfile, shutil, filecmp
import junc_utils

# hg38 test data created by make_hg38_test_data.py (mutations and SVs of HCC1954 called on hg38 WGS)
class TestAssociate(unittest.TestCase):

    def setUp(self):
        self.parser = junc_utils.parser.create_parser()
        self.data_dir = os.path.dirname(os.path.abspath(__file__)) + "/data/hg38"
        self.tmp_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp_dir)


    # annovar format, where the reference genome is used for the indels
    def test1(self):

        output_file = self.tmp_dir + "/HCC1954_BREAST.SJ.out.filter.annotate.associate.tab"
        args = self.parser.parse_args(["associate", self.data_dir + "/HCC1954_BREAST.SJ.out.filter.annotate.tab",
                                       self.data_dir + "/HCC1954_BREAST.mutation.txt", output_file,
                                       "--reference", self.data_dir + "/reference.masked.fa.gz"])
        args.func(args)

        self.assertTrue(filecmp.cmp(output_file, self.data_dir + "/HCC1954_BREAST.SJ.out.filter.annotate.associate.tab", shallow=False))


    # vcf format, which gives the same result as test1
    def test2(self):

        output_file = self.tmp_dir + "/HCC1954_BREAST.SJ.out.filter.annotate.associate.tab"
        args = self.parser.parse_args(["associate", self.data_dir + "/HCC1954_BREAST.SJ.out.filter.annotate.tab",
                                       self.data_dir + "/HCC1954_BREAST.mutation.vcf", output_file])
        args.func(args)

        self.assertTrue(filecmp.cmp(output_file, self.data_dir + "/HCC1954_BREAST.SJ.out.filter.annotate.associate.tab", shallow=False))


    def test3(self):

        output_file = self.tmp_dir + "/HCC1954_BREAST.SJ.out.filter.annotate.associate_sv.tab"
        args = self.parser.parse_args(["associate", "--sv", self.data_dir + "/HCC1954_BREAST.SJ.out.filter.annotate.tab",
                                       self.data_dir + "/HCC1954_BREAST.genomonSV.txt", output_file])
        args.func(args)

        self.assertTrue(filecmp.cmp(output_file, self.data_dir + "/HCC1954_BREAST.SJ.out.filter.annotate.associate_sv.tab", shallow=False))


if __name__ == "__main__":
    unittest.main()
