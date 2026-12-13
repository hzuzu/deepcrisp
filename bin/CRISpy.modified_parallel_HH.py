#!/usr/bin/env python3


# based on https://github.com/patrickc01/CRIS.py (GPL-3.0)
# This modified version is also distributed under the GNU GPL v3.0; see LICENSE.
# parallel adaptation by Ning; further modified by Huzaifa Hassan (see notes below)
# Huzaifa Hassan modified this script on 02/14/2024 to .compute(scheduler='threads')
# Huzaifa Hassan modified this script on 06/07/2025 to remove dask and read input from a CRISpy reference sheet
# included a input for fastq files

from __future__ import print_function
from __future__ import division

import os
import glob
import sys
import csv

import six

from collections import Counter
from collections import OrderedDict

import pandas as pd

# import dask
# from dask import dataframe as dd
# from dask.multiprocessing import get

try:
	# python 2
	from itertools import izip
except ImportError:
	# python 3
	izip = zip

import argparse

# arguments
def load_args():
	args_parser = argparse.ArgumentParser()
	args_parser.add_argument('-s', '--sample', help='input sample csv file', type=str)
	args_parser.add_argument('-f', '--fastq_dir', help='input fastq files directory', type=str, default='.')
	args_parser.add_argument('-o', '--out', help='output folder path', type=str)
	# args_parser.add_argument('-p', '--threads', help='Number of cpu processes/cores (default: 1)', type=int, default=1)
	args = args_parser.parse_args()

	sample_csv = args.sample # sample csv
	fastq_dir = args.fastq_dir # fastq files directory
	out_dir = args.out # out folder
	# cpu_cores = args.threads # cpu cores

	if sample_csv is None:
		print('Option -s is not properly set. Please check.')
		args_parser.print_help()
	elif not os.path.isfile(sample_csv):
		print('File %s does not exist. Please check.' %(sample_csv))
		args_parser.print_help()
	elif out_dir is None:
		print('Option -o is not properly set. Please check.')
		args_parser.print_help()

	return sample_csv, out_dir, fastq_dir

def get_parameters():
	# Note to user
	# Change text inside of quote marks ('YOUR DNA SEQUENCES GO HERE') for your experiment. 
	# Case of text does not matter.
	ID = ''
	ref_seq = str.upper('')
	seq_start = str.upper('')
	seq_end = str.upper('')
	fastq_files = ''
	test_list = [
		str(''), str.upper(''), 
		str(''), str.upper(''), 
		str(''), str.upper('')
	]

	return ID, ref_seq, seq_start, seq_end, fastq_files, test_list


def pairwise(iterable):
	# Make an ordered dictionary from items in in test list
	# "s -> (s0, s1), (s2, s3), (s4, s5), ..."
	a = iter(iterable)

	return izip(a, a)

def make_project_directory(save_dir):
	# Create a project directory to store files in
	cwd = os.getcwd()   # Get current working directory
	try:
		os.stat(save_dir)
	except:
		os.mkdir(save_dir)

def write_to_file(record_entry, f):
	# Writes results to the results_counter.txt file.
	# Method of inserting space between each well to make the .txt file easier to read.
	# Based on # of items in well list
	f.write('\n')
	for record in record_entry: # record entry is a giant list (master_Record) that contains well-lists as elements
		for line in record:
			if len(record) > 2:
				f.write(str(line) + '\n')
			else:
				pass
		if len(line) > 2:
			f.write('\n\n') 
		else:
			pass

def make_counter(indel_size_list, current_fastq_file, dict_Counters, c_Counter, SNP_test, raw_wt_counter):
	top_common = 12 # Number of top found reads to write to results_counter .txt file
	temp_counter = Counter(indel_size_list).most_common(top_common) # Count top indels present in fastq file
	temp_dict = OrderedDict()

	# If there are not a total of at least 'top_common' common reads from the summary file, 
	# fill the spaces with NA, NA
	if len(Counter(indel_size_list).most_common(top_common)) < top_common:
			for i in range(0, top_common - len(Counter(indel_size_list).most_common(top_common))):
				temp_counter.append(('NA', 'NA'))
	else:
		pass

	temp_dict['Name'] = str(current_fastq_file) # Fill in Name column of CSV file with the file fastq name
	temp_dict['Sample'] = '' # Makes a blank column for user to fill in sample names

	counter = 1
	
	for k in dict_Counters:
		try:
			temp_dict[k] = str(str(dict_Counters[k]) + ' (' + str(format((dict_Counters[k] / c_Counter * 100), '.1f')) + '%)')
			temp_dict[str('%' + k)] = str(format((dict_Counters[k] / c_Counter) * 100, '.1f'))
			temp_dict['Total'] = c_Counter
			temp_dict['SNP_test'] = SNP_test
			temp_dict['raw_wt_counter'] = raw_wt_counter
			temp_dict['Total_indel'] = str((format(((c_Counter - indel_size_list.count(0)) / c_Counter) * 100, '.1f')))
		except ZeroDivisionError:
			pass
		
	for k, g in temp_counter: # Fill in top indels sizes and amount
		temp_dict['#' + str(counter) + '-Indel'] = k

		try:
			# temp_dict['z%Indel'+str(counter)]= format(g/c_Counter *100, '.1f')
			temp_dict['#' + str(counter) + '-Reads(%)'] = str(g) + ' ('+ str(format(g / c_Counter * 100, '.1f')) + '%)'
		except TypeError:
			pass

		counter += 1

	return temp_dict

def search_fastq(ID, ref_seq, seq_start, seq_end, fastq_files, test_list, out_dir):
	print('Processing %s...' %(ID))

	# Process the fastq file and look for reads
	test_dict=OrderedDict() # Name, Sequence of each item that is being searched for
	dict_Counters = OrderedDict() # Name, Count of each item in the dictionary being searched for (ie current_fastq_file)
	
	master_distance_and_count_summary = []
	save_dir = os.getcwd() + '/' + str(ID) + '/'
	
	fastq_counter = 0 # Count the number of fastq_files with reads
	master_Record = [] # Master list, Master list contains lists
	indel_size_list = [] # list of indel sizes found in the fastq.  For each read, one indel size is recorded
	csv_summary_df = pd.DataFrame()
	master_distance_and_count_summary = []

	for x, y in pairwise(test_list): # Create an ordered dictionary of items in test_list
		test_dict[str(x)] = str(y).upper() # Make sure the sequence is upper case and the name is a string

	# save_dir
	# save_dir = os.getcwd() + '/' + str(ID) + '/'
	save_dir = os.path.abspath(os.path.join(out_dir, str(ID)))
	print('Output directory: {}'.format(save_dir))
	make_project_directory(save_dir)

	# file_name = save_dir + 'results_counter ' + ID + '.txt'
	file_name = os.path.join(save_dir, 'results_counter.%s.txt' %(ID))
	f = open(file_name, 'w')

	# Expected size of WT read, the distance between the two anchor points made from seq_start and seq_end
	wt_distance = ref_seq.find(seq_end) + len(seq_end) - ref_seq.find(seq_start)
	f.write(ID + '\n')
	f.write(str('seq_start: ' + seq_start + '\n'))
	f.write(str('seq_end: ' + seq_end + '\n'))
	f.write('Test_Sequences: \n')

	# Go through the test_dict and write each item that is being searched for
	for key, value in six.iteritems(test_dict):
		f.write(str(key) + ': ' + value + '\n')
		print(key, value)
		dict_Counters[str(key)] = 0
	
	# The expected distance between  seq_start and seq_end if the DNA is WT/ REF
	print('Expected WT distance: {}'.format(wt_distance))
	if wt_distance < 0:
		f.write(
			'\n\n WARNING: THIS IS NOT GOING TO GIVE YOU THE FULL DATA. ' + 
			'YOUR EXPECTED WT DISTANCE IS LESS THAN 0, it is: {}\n  '.format(wt_distance) + 
			'Check your seq_start and seq_end again\n'
		)
	else:
		pass

	print('Program Running')
	# For each clone (really each fastq file in directory), open the file as "clone"
	# for each_fastq_file in glob.glob(fastq_files):
	fastq_pattern = os.path.join(fastq_dir, fastq_files) # add fastq_dir to the fastq_files pattern
	print(f'Searching for fastq files with pattern: {fastq_files} in directory: {fastq_dir}')
	for each_fastq_file in glob.glob(fastq_pattern):
		c_Counter = 0 # Reset control counter to 0, this counter counts how many times both seq_start and seq_end are found in a line.
		start_counter = 0 # How many times seq_start is found in a fastq file, used for SNP check
		end_counter = 0 # How many times seq_end is found in a fastq file, used for SNP check
		raw_wt_counter = 0 # Calculate how many times first item in test_list is found in fastqfile, a check for SNPs
		
		# RESET DICT COUNTERS TO 0
		for items in test_dict:
			dict_Counters[str(items)] = 0

		indel_size_list = [] # List of all the indel sizes found in each file
		fastq_name = str(each_fastq_file) # Well name that contains the clone being screened
		# List of all the lines found in a fastq file.  These lines must contain both seq_start and seq_end. 
		# Used to find most highly occuring sequences
		line_list =[]
		
		current_fastq_file = open(str(each_fastq_file), 'r')
		for line in current_fastq_file: # For each line in the fastq file
			# Counts the number of times the first item in test_dict is found in ANY of the lines of the fastq file. 
			# This is a check in case SNPs are in BOTH seq_start and seq_end
			if list(test_dict.items())[0][1] in line:
				raw_wt_counter += 1

			if line.find(seq_start) > 0 and line.find(seq_end) > 0:
				c_Counter += 1
				start_counter += 1 # Count # of times seq_start is found
				end_counter += 1 # Count # of times seq_end is found

				read_start = line.find(seq_start)
				read_end = line.find(seq_end) + len(seq_end)
				indel_size = line.find(seq_end) + len(seq_end) - line.find(seq_start) - wt_distance

				indel_size_list.append(indel_size)
				line_list.append(line[read_start:(read_end)])
				
				for item in test_dict:
					if test_dict[item] in line:
						dict_Counters[item] += 1
					else:
						pass
			elif line.find(seq_start) > 0 and line.find(seq_end) < 0: # If seq_start is found and seq_end is not found, for SNPT test
				start_counter += 1
			elif line.find(seq_end) > 0 and line.find(seq_start) < 0: # If seq_end is found and seq_start is not found, for SNP test
				end_counter += 1
			else:
				pass
		current_fastq_file.close()

		try:
			SNP_test = format(start_counter / end_counter, '.2f') # Compare counts of seq_start and seq_end for SNP test
		except ZeroDivisionError:
			pass

		try:
			# Calculate raw_wt_counter
			raw_wt_counter = (str(str(raw_wt_counter) + ' ('+ 
				format((raw_wt_counter / dict_Counters[list(test_dict.items())[0][0]]), '.1f') + ')'))
		except ZeroDivisionError:
			pass

		if c_Counter == 0 :
			pass
		elif c_Counter > 10 :  # if more than 10 control read counts, record data
			print('{}: Total_reads:{}, {}'.format(fastq_name, str(c_Counter).ljust(2), list(dict_Counters.items())))

			fastq_counter += 1
			test_list_string = str(' Testing: ')
			
			for k, v in list(dict_Counters.items()):
				test_list_string = test_list_string + '({}:{}), '.format(k, v)

			temp = Counter(line_list).most_common(12)
			# summary_line is a list, format: 
			# Miller-Plate13-C01 TOTAL:2072 OrderedDict([('g3', 2010), ('Block_Only', 0), ('Mod_Only', 2), ('Block_Mod', 0), ('Full', 0)])      
			# [(0, 2070), (-1, 2)]
			summary_line = ([str(fastq_name) + ' TOTAL:' + str(c_Counter) + ' ' + test_list_string + '     ' + 
				'Top_reads:' + str(Counter(indel_size_list).most_common(12))])

			for k, v in temp: # Append the top found DNA sequences to summary_line
				summary_line.append('{} , {}'.format(k, v))

			master_Record.append(summary_line)
			master_distance_and_count_summary.append(make_counter(indel_size_list, str(fastq_name), dict_Counters, c_Counter, 
				SNP_test, raw_wt_counter))
		else:
			 pass

	print('SUMMARY')
	# make_project_directory(ID)
	#print master_distance_and_count_summary
	pd_columns = ['Name', 'Sample', 'Total', 'Total_indel', '#1-Indel', '#1-Reads(%)', '#2-Indel', '#2-Reads(%)', '#3-Indel', 
		'#3-Reads(%)', '#4-Indel', '#4-Reads(%)', '#5-Indel', '#5-Reads(%)', '#6-Indel', '#6-Reads(%)', '#7-Indel', '#7-Reads(%)', 
		'#8-Indel', '#8-Reads(%)', 'SNP_test', 'raw_wt_counter']

	# Need to flip order of items in dictionary.  That way when they are inserted into the excel list, the order will come out correct
	flip_dict = list(test_dict.items())
	flip_dict.reverse()
	flip_dict=OrderedDict(flip_dict)

	# Insert the items from test_dict into position 3 for the column output, after 'Total'
	for k, v in six.iteritems(flip_dict):
		pd_columns.insert(3, k)
	
	#Insert the % values for test_dic at the end
	for k, v in six.iteritems(test_dict):
		pd_columns.append(str('%' + k))

	csv_summary_df = pd.DataFrame.from_records(master_distance_and_count_summary, index='Name', columns=pd_columns)
	csv_summary_df.index = csv_summary_df.index.map(lambda x: os.path.basename(x))
	csv_summary_df = csv_summary_df.sort_index()
	csv_summary_df = csv_summary_df[pd.notnull(csv_summary_df['Total'])]
	
	try:
		# csv_summary_df.to_csv(str(save_dir+ID)+'.csv') # Filename to save csv as
		csv_summary_df.to_csv(os.path.join(save_dir, '%s.csv' %(ID)))
	except (IOError):
		print('ERROR. Script did not execute properly.')
		print('The requested .csv file {} is either open or you do not have access to it.'.format(os.path.join(save_dir, '%s.csv' %(ID))) + 
			' If open, please close file and rerun program')
		
	master_Record = sorted(master_Record)
	print('Total wells with product: %d' %(fastq_counter))
	write_to_file(master_Record, f)
	f.close()

	return 0

if __name__ == '__main__':
	sample_csv, out_dir, fastq_dir = load_args()

	if (sample_csv is not None) and (os.path.isfile(sample_csv)) and (out_dir is not None):
		print('CRIS.py \nMain program')
		# ID, ref_seq, seq_start, seq_end, fastq_files, test_list = get_parameters()
		sample_df = pd.read_csv(sample_csv, sep=',')

		sample_df_list = []
		group_cols = ['file', 'ID', 'ref_seq', 'seq_start', 'seq_end', 'fastq_files']

		for _, group in sample_df.groupby(group_cols):
			d = dict(zip(group_cols, group.iloc[0][group_cols]))

			test_list_flat = []
			for name, seq in zip(group['test_list_name'], group['test_list_seq']):
				test_list_flat.append(name)
				test_list_flat.append(seq)
			d['test_list'] = test_list_flat
			sample_df_list.append(d)

		for row in sample_df_list:
			search_fastq(row['ID'],
				row['ref_seq'],
				row['seq_start'],
				row['seq_end'],
				row['fastq_files'],
				row['test_list'],
				out_dir)

		# if len(sample_df) < cpu_cores:
		# 	print('Sample sheet has fewer rows than specified -p option. Will use %d cores instead' %(len(sample_df)))

		# cpu_cores = int(min(len(sample_df), cpu_cores))

		# # to dask df
		# sample_ddf = dd.from_pandas(sample_df, npartitions=cpu_cores)

# 	# Columns we need non‐blank
# 	required = ['ID','ref_seq','seq_start','seq_end','fastq_files','Guide']

# 	res = (
# 		sample_ddf
# 		.map_partitions(lambda df: 
# 			# drop rows missing any required field
# 			df.dropna(subset=required)
# 			.loc[lambda d: (d[required] != '').all(axis=1)]
# 			.apply(
# 				lambda row: search_fastq(
# 					row['ID'],
# 					row['ref_seq'].upper(),
# 					row['seq_start'].upper(),
# 					row['seq_end'].upper(),
# 					row['fastq_files'],
# 					['Guide', row['Guide'].upper()],
# 					out_dir
# 				),
# 				axis=1
# 			), 
# 			meta=('name', 'str')
# 		)
# 		.compute(scheduler='threads')
# )

	print('Done')
