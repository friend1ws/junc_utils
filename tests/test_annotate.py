#! /usr/bin/env python

import unittest
import os, tempfile, shutil, filecmp
import junc_utils

class TestAnnotate(unittest.TestCase):

    def setUp(self):
        self.parser = junc_utils.parser.create_parser()
        self.data_dir = os.path.dirname(os.path.abspath(__file__)) + "/data/hg38"
        self.tmp_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp_dir)


    def test1(self):

        output_file = self.tmp_dir + "/HCC1954_BREAST.SJ.out.filter.annotate.tab"
        args = self.parser.parse_args(["annotate", self.data_dir + "/HCC1954_BREAST.SJ.out.filter.tab", output_file])
        args.func(args)

        self.assertTrue(filecmp.cmp(output_file, self.data_dir + "/HCC1954_BREAST.SJ.out.filter.annotate.tab", shallow=False))


if __name__ == "__main__":
    unittest.main()
