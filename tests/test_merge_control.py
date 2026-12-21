#! /usr/bin/env python

import unittest
import os, gzip, tempfile, shutil
import junc_utils

class TestMergeControl(unittest.TestCase):

    def setUp(self):
        self.parser = junc_utils.parser.create_parser()
        self.data_dir = os.path.dirname(os.path.abspath(__file__)) + "/data/hg38"
        self.tmp_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp_dir)


    def test1(self):

        input_list_file = self.tmp_dir + "/SJ_out_tab_list.txt"
        with open(input_list_file, 'w') as hout:
            for sample in ["COLO829_SKIN", "HCC1954_BREAST", "NCIH2009_LUNG"]:
                print(self.data_dir + "/" + sample + ".SJ.out.tab", file = hout)

        output_file = self.tmp_dir + "/merge_control.bed.gz"
        args = self.parser.parse_args(["merge_control", input_list_file, output_file])
        args.func(args)

        # compare the decompressed content, because the bytes of bgzip output depend on the htslib build
        with gzip.open(output_file, 'rb') as hin1, gzip.open(self.data_dir + "/merge_control.bed.gz", 'rb') as hin2:
            self.assertTrue(hin1.read() == hin2.read())


if __name__ == "__main__":
    unittest.main()
