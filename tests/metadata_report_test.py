"""
Tests for the metadata table reported by metadata_report.py
"""
import os
import sys
import subprocess
import pandas as pd

METADATA = """sample	date	year	coverage	lineage
sample1	2021-12-27	2021	10	A
sample2	2022-01-02	2021	20	A
sample3	2022-01-03	2022	30	B
sample4		2020/21	40	B
"""

def run_metadata_report(folder, *arguments):

	metadata = os.path.join(str(folder), "metadata.tsv")
	with open(metadata, "w") as f:
		f.write(METADATA)

	output = os.path.join(str(folder), "TEST")
	subprocess.check_output([sys.executable, os.path.join("scripts", "metadata_report.py"), "-m", metadata, "-o", output, *arguments])
	return output

def read_table(name):

	return pd.read_csv(name, sep = "\t", dtype = str, keep_default_na = False)

def test_iso_week(tmp_path):

	output = run_metadata_report(tmp_path, "--frequency-matrix", "lineage,iso_week")

	metadata = read_table(output + "_metadata_w_partitions.tsv")
	assert(metadata["iso_year"].tolist() == ["2021", "2021", "2022", ""])
	assert(metadata["iso_week"].tolist() == ["2021W52", "2021W52", "2022W01", "-W--"])

	matrix = read_table(output + "_lineage_iso_week_freq_matrix.tsv").set_index("iso_week")
	assert(matrix.loc["2021W52", ["A", "B"]].tolist() == ["1.0", "0.0"])
	assert(matrix.loc["2022W01", ["A", "B"]].tolist() == ["0.0", "1.0"])

def test_year_original(tmp_path):

	metadata = read_table(run_metadata_report(tmp_path) + "_metadata_w_partitions.tsv")
	assert(metadata["year"].tolist() == ["2021", "2022", "2022", ""])
	assert(metadata["year_original"].tolist() == ["2021", "2021", "2022", "2020/21"])

def test_numeric_filters(tmp_path):

	expected = {
		"<": ["sample1"],
		"<=": ["sample1", "sample2"],
		">": ["sample3", "sample4"],
		">=": ["sample2", "sample3", "sample4"]
	}
	for operation, samples in expected.items():
		output = run_metadata_report(tmp_path, "-f", "coverage " + operation + " 20")
		assert(read_table(output + "_metadata_w_partitions.tsv")["sample"].tolist() == samples)
