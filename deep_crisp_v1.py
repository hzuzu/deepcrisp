#!/usr/bin/python

#import packages
import subprocess as sb
import os
import shutil
import pandas as pd
import argparse

parser = argparse.ArgumentParser(usage = "\npython deep_crisp.py -f <Enter Flow cell ID> -o <Output directory> -d <Submssion sheet containing amplicon information in csv format>", description='Script to analyze Targeted Deep-Seq data')
parser.add_argument("-f" , "--flowcell", help='LIMS flow Cell ID', required = True,  metavar='')
parser.add_argument("-o" , "--output_dir", help='Output Directory',  metavar='')
parser.add_argument("-d" , "--submission_sheet", help='Path of Deep seq submssion sheet in csv format', required = True,  metavar='')
parser._optionals.title = 'Arguments'

#Check if flowcell ID is present
args = parser.parse_args()
if args.flowcell:
    name = args.flowcell
else:
    print('\n' + 'Enter flow cell ID' +'\n')

path = os.getcwd()
#Check if output direcory is present, else create
if args.output_dir:
    if os.path.isdir(args.output_dir) == True :      
        if path in args.output_dir:
            if args.output_dir.endswith('/'):
                working_dir = args.output_dir
            else:
                working_dir = args.output_dir + '/'
        else:
            if args.output_dir.endswith('/'):
                working_dir = path + '/' + args.output_dir
            else:
                working_dir = path + '/' + args.output_dir + '/'
    else:
        cmd_mkdir = 'mkdir -p %s' %args.output_dir
        sb.call(cmd_mkdir, shell=True)
        if path in args.output_dir:
            if args.output_dir.endswith('/'):
                working_dir = args.output_dir
            else:
                working_dir = args.output_dir + '/'
        else:
            if args.output_dir.endswith('/'):
                working_dir = path + '/' + args.output_dir
            else:
                working_dir = path + '/' + args.output_dir + '/'       
else:
    sb.call('mkdir -p results_DeepCrisp', shell=True)
    working_dir = working_dir = path + '/results_DeepCrisp/'
 
if args.submission_sheet:
    deep_sequencing_sheet = args.submission_sheet
else:
    deep_sequencing_sheet = ('\n' + 'Enter submission sheet in csv format' +'\n')

print('\nAnalysis Started \n')

#Read in Deep sequencing sheet
amplicons = {}
with open(deep_sequencing_sheet, 'r') as f:
    next(f)
    for lines in f:
        line = lines.strip().split(",")
        if line[0] not in amplicons.keys():
            amplicons[line[0]] = [[str(line[2]),str(line[6]).upper()]]
        else:
            amplicons[line[0]].append([str(line[2]),str(line[6]).upper()])        
f.close()

#change working directory to working directory
os.chdir(working_dir)

#Create Output folders
sb.call('mkdir -p input/ fastqfiles/ scripts/ Align/bowtie/bam_split/ Align/bowtie/bowtie_aligned/ Align/bowtie/index/fasta_files Align/bowtie/index/individual_amplicon Align/bowtie/index/index Align/bowtie/mapped Align/bowtie/unmapped Align/extracted_seq Align/fastx_trim Align/bowtie/fastx_collapser/', shell = True)
sb.call('mkdir -p flash MSA_ClustalO MSA_Visualization top_10Sequences', shell = True)
sb.call('mkdir -p error_logs/fastx error_logs/flash error_logs/MSA_ClustalO error_logs/MSA_Visualization error_logs/top_10Sequences error_logs/sub', shell = True)


#Create bash script to copy files and delete 'Undetermined fastq files'
copy_script = working_dir + "scripts/copy.sh"
fc1 = "cd %s/" % os.environ.get("DEEPCRISP_MISEQ_ANALYSIS_DIR", ".")
fc2 = "cd *%s"%(name)
fc3 = "cp SampleSheet.csv %s"%(working_dir)
fc4 = "cd Alignment_1/*/Fastq/"
fc5 = "cp -r  *R1*.fastq.gz %sinput/" %(working_dir)
fc6 = "cp -r  *R2*.fastq.gz %sinput/" %(working_dir)
fc7 = "cd %sinput" %(working_dir)
fc81 = "rm -rf *Undetermined*"
fc9 = "cd %s" %(working_dir)
with open(copy_script,"w") as f:
    l = "#!/bin/bash" + "\n" + "#bash script to copy fastq files and run fastqc" + "\n" + fc1 + "\n" + fc2 + "\n" + fc3 + "\n" + fc4 + "\n" + fc5 + "\n" + fc6  + "\n" + fc7 + "\n" + fc81 + "\n" + fc9
    f.write(l)
f.close()
cmd_CopyChmod = 'chmod +x ' + copy_script
sb.call(cmd_CopyChmod, shell = True)
sb.call(copy_script, shell = True)

data_path = working_dir + 'input/'
file_pref = set()

#Read fastq files (have a differnt delimiters than wat is n sample sheet/deep seq sheet)
for r,d,f in os.walk(data_path):
    for filenames in f:
        if filenames.endswith('.fastq.gz'):
            sample_split = filenames.split("_")
            sample_split_2 = sample_split[0].split('-')
            file_name =  str(sample_split[0]) + '_' + str(sample_split[1]) + '_L001_'
            file_pref.add((file_name, sample_split_2[1]))

#Trim to 20 bases of each read pair ends
flash = "flash"  # FLASH 1.2.11 on PATH
for names, well in file_pref:
    sample_1 = names + 'R1_001.fastq.gz'
    sample_2 = names + 'R2_001.fastq.gz'
    cmd_flash = '%s %s%s %s%s -o flash/%s -O --max-overlap 300 > %serror_logs/flash/%s_flash.error 2>&1' %(flash, data_path, sample_1,data_path, sample_2, well, working_dir, well) 
    cmd_trim_1 = 'gunzip -c %s%s | fastx_trimmer -l 20 -z -o %sAlign/fastx_trim/trim_%s' %(data_path, sample_1, working_dir, sample_1)
    cmd_trim_2 = 'gunzip -c %s%s | fastx_trimmer -l 20 -z -o %sAlign/fastx_trim/trim_%s' %(data_path, sample_2, working_dir, sample_2)
    #sb.call(cmd_flash, shell = True)
    commands = (cmd_flash, cmd_trim_1, cmd_trim_2)
    for cmd in commands:
        sb.call(cmd, shell=True)
		#print(cmd)

#create fasta sequences from amplicions for bowtie indexing
for k, v in amplicons.items():
    file_name = '%sAlign/bowtie/index/fasta_files/%s.fasta' %(working_dir, str(k))
    k_amplicons = open(file_name, 'w+')
    for i,j in v:
            l = ">" + i +"\n" + j + "\n"
            k_amplicons.write(l)
    k_amplicons.close()

#create bowtie indexes
for k, v in amplicons.items():
    file_name = '%sAlign/bowtie/index/fasta_files/%s.fasta' %(working_dir, str(k))
    index_cmd = 'bowtie2-build -f %s %sAlign/bowtie/index/index/%s -q' %(file_name, working_dir, k)
    sb.call(index_cmd, shell = True)   

#match input fastq filenames
input_path = working_dir + str('fastq_files/')
samples_R1 =[]

for r,d,f in os.walk(input_path):
    for filenames in f:
        for k,v in amplicons.items():
            if k in filenames:
                if 'R1' in filenames:
                    samples_R1.append((k, filenames))

#Run Bowtie, extract mapped reads and split bam files according to amplicons
for names, well in file_pref:
    cmd_bowtie = 'bowtie2 -p 8 -x %sAlign/bowtie/index/index/%s -q -1 %sAlign/fastx_trim/trim_%sR1_001.fastq.gz -2 %sAlign/fastx_trim/trim_%sR2_001.fastq.gz --no-discordant --no-mixed -N 1 --sam-no-qname-trunc 2>%sAlign/bowtie/bowtie_aligned/%s.bowtie.error | samtools view -bS -o %sAlign/bowtie/bowtie_aligned/%s.bam' %(working_dir , well, working_dir, names, working_dir, names,working_dir, well, working_dir, well)
    cmd_mapped_reads = 'samtools view -b -F 4 %sAlign/bowtie/bowtie_aligned/%s.bam > %sAlign/bowtie/mapped/%s_mapped.bam' %(working_dir, well, working_dir, well)
    #cmd_unmapped_reads = 'samtools view -b -f 4 Align/bowtie/bowtie_aligned/%s.bam > Align/bowtie/unmapped/%s_unmapped.bam'  %(well, well)
    cmd_bamsplit = 'bamtools split -in %sAlign/bowtie/mapped/%s_mapped.bam -reference' %(working_dir, well)
    all_cmd = (cmd_bowtie, cmd_mapped_reads, cmd_bamsplit)
    for commands in all_cmd:
        sb.call(commands, shell = True)

#Create Alignment summary file
parsed_rows = []
for r,d,f in os.walk(working_dir + 'Align/bowtie/bowtie_aligned'):
    for filenames in f:
        if filenames .endswith('.bowtie.error') :
            file_name = str(r) + '/' + filenames   
            with open(file_name) as f:
                temp_list = []
                name = str(file_name).strip().split('/')[-1]
                temp_list.append(name.replace('.bowtie.error', ""))
                for lines in f:
                    line = lines.strip().split(' ')
                    temp_list.extend((line[0], line[1]))
                words = [w.replace('%', '') for w in temp_list]
                parsed_rows.append(words)
       
col_names = ['Name', 'Total reads','na1','na2', 'na3','Unaligned reads','Percentage of Unaligned reads', 'Single mapped reads', 'Single mapped percentage', 'Multi mapped reads','Multi mapped percentage', 'Overall Alignment rate','na4']
df_align = pd.DataFrame.from_records(parsed_rows, columns = col_names)
df_dropped = df_align.drop(['na1','na2', 'na3','na4'], axis=1)
df_dropped['Percentage of Unaligned reads'] = df_dropped['Percentage of Unaligned reads'].str.replace('(','')
df_dropped['Percentage of Unaligned reads'] = df_dropped['Percentage of Unaligned reads'].str.replace(')','')
df_dropped['Multi mapped percentage'] = df_dropped['Multi mapped percentage'].str.replace(')','')
df_dropped['Multi mapped percentage'] = df_dropped['Multi mapped percentage'].str.replace('(','')
df_dropped['Single mapped percentage'] = df_dropped['Single mapped percentage'].str.replace(')','')
df_dropped['Single mapped percentage'] = df_dropped['Single mapped percentage'].str.replace('(','')
df_sorted = df_dropped.sort_values(by=['Name'])
df_sorted.to_csv(working_dir + "Alignment_summary.csv",index=False)


#Move split files to 'bam_split' folder
dest = working_dir + 'Align/bowtie/bam_split/'
split_path = working_dir + 'Align/bowtie/mapped/'
for r,d,f in os.walk(split_path):
    for filenames in f:
        if 'REF' in filenames:
            shutil.move((split_path + filenames), (dest))

#Rename split files
for r,d,f in os.walk(dest):
    for filenames in f:
        #print(filenames)
        new_1 = filenames.strip().split(".")
        new_name = new_1[1].replace('REF_', "") + "." + new_1[-1]
        os.rename((dest + filenames), (dest + new_name))


#Create Bash script to convert bam to fastq
bamf1 = "#!/bin/bash"
bamf2 = "#bash script to convert bam to fastq"
bamf3 = "cd " + working_dir + "Align/bowtie/bam_split/"
bamf4 = "for f in *.bam; do samtools bam2fq $f > $f.fastq 2>$f.error; done"
bamf5 = "for f in *.fastq; do grep \"^@\" $f | sed \"s/^@//g\" | sed \"s/ .*//g\" | sort | uniq > $f.headers; done"
bamf6 = "cd %s" %(working_dir)

bam2fq_script = working_dir + "scripts/bam2fq.sh"
with open(bam2fq_script,"w") as f:
    l = bamf1 + "\n" + bamf2 + "\n" + bamf3 + "\n" + bamf4 + "\n" + bamf5 + "\n" + bamf6
    f.write(l)

cmd_bam2fqChmod = 'chmod +x ' + bam2fq_script
sb.call(cmd_bam2fqChmod, shell = True)
sb.call(bam2fq_script, shell = True)
  

#extract reads from original files based on header sequences
#Run Fastx_collapser, MSA, MSA Viewer

#Coloring scheme for Mview
deep_crisp_color ='''[DeepCrisp]
#DNA: highlight nucleotide types
#symbols =>  color                #comment
.        ->  dark-gray            #wildcard/mismatch
Aa       =>  green		          #adenosine
Cc       =>  blue 	              #cytosine
Gg       =>  black                #guanine
Tt       =>  red	                 #thymine
Uu       =>  dull-blue            #uracil
'''


f = open(working_dir + 'scripts/deep_crisp.txt','w')
f.write(deep_crisp_color)
f.close()

for k,v in amplicons.items():
    for i,j in v:
        with open(working_dir + 'Align/bowtie/index/individual_amplicon/%s.fasta'%(i), 'w') as f:
            amplicon = '>' + i +'\n' + j + '\n'
            f.write(amplicon)
        cmd_sub_filename = working_dir + 'Align/bowtie/bam_split/%s.bam.fastq.headers' %(i)
        if os.path.isfile(cmd_sub_filename) and os.stat(cmd_sub_filename).st_size != 0:        
            cmd_extract =  'seqtk subseq %sflash/%s.extendedFrags.fastq %sAlign/bowtie/bam_split/%s.bam.fastq.headers > %sfastqfiles/%s.fastq 2>%serror_logs/sub/%s.error' %(working_dir, k,working_dir, i, working_dir, i, working_dir, i)
            sb.call(cmd_extract, shell = True)
        cmd_extract_filename = working_dir + 'fastqfiles/%s.fastq' %(i)
        if os.path.isfile(cmd_extract_filename) and os.stat(cmd_extract_filename).st_size != 0:
            cmd_fastx_collapser = 'fastx_collapser -v -i %sfastqfiles/%s.fastq | head -20  > %sAlign/bowtie/fastx_collapser/%s.fasta 2>%serror_logs/top_10Sequences/%s.top10.error' %(working_dir, i, working_dir, i, working_dir, i)
            sb.call(cmd_fastx_collapser, shell = True)
            cat_files = 'cat %sAlign/bowtie/index/individual_amplicon/%s.fasta %sAlign/bowtie/fastx_collapser/%s.fasta > %stop_10Sequences/%s.fasta 2>%serror_logs/fastx/%s.fastx.error' %(working_dir, i, working_dir, i, working_dir, i, working_dir, i)
            sb.call(cat_files, shell = True)
        cmd_fastx_collapser_filename = working_dir + 'top_10Sequences/%s.fasta' %(i)
        if os.path.isfile(cmd_fastx_collapser_filename) and os.stat(cmd_fastx_collapser_filename).st_size != 0:
            cmd_MSA_clustalo = 'clustalo -i %stop_10Sequences/%s.fasta -o  %sMSA_ClustalO/%s.fasta --outfmt=fa  --dealign > %serror_logs/MSA_ClustalO/%s_MSA.error' %(working_dir, i, working_dir, i, working_dir, i)
            sb.call(cmd_MSA_clustalo, shell = True)
        cmd_MSA_filename = working_dir + 'top_10Sequences/%s.fasta' %(i)
        if os.path.isfile(cmd_MSA_filename) and os.stat(cmd_MSA_filename).st_size != 0:
            cmd_mview = ' mview -in fasta -html head -width 160 -coloring any -colorfile %sscripts/deep_crisp.txt -css on -colormap DeepCrisp -coloring any %sMSA_ClustalO/%s.fasta > %sMSA_Visualization/%s.html 2> %serror_logs/MSA_Visualization/%s_mview.error' %(working_dir, working_dir, i, working_dir, i, working_dir, i)
            sb.call(cmd_mview, shell = True)
print("Done!")
