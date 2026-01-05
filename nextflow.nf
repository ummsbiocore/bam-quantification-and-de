$HOSTNAME = ""
params.outdir = 'results'  

def pathChecker(input, path, type){
	def cmd = "mkdir -p check && mv ${input} check/. "
	if (!input || input.empty()){
		input = file(path).getName().toString()
		cmd = "mkdir -p check && cd check && ln -s ${path} ${input} && cd .."
		if (path.indexOf('s3:') > -1 || path.indexOf('S3:') >-1){
			def recursive = (type == "folder") ? "--recursive" : ""
			cmd = "mkdir -p check && cd check && aws s3 cp ${recursive} ${path} ${workDir}/${input} && ln -s ${workDir}/${input} . && cd .."
		} else if (path.indexOf('gs:') > -1 || path.indexOf('GS:') >-1){
			if (type == "folder"){
				cmd = "mkdir -p check ${workDir}/${input} && cd check && gsutil rsync -r ${path} ${workDir}/${input} && cp -R ${workDir}/${input} . && cd .."
			} else {
				cmd = "mkdir -p check && cd check && gsutil cp ${path} ${workDir}/${input} && cp -R ${workDir}/${input} . && cd .."
			}
		} else if (path.indexOf('/') == -1){
			cmd = ""
		}
}
	return [cmd,input]
}
if (!params.custom_additional_genome){params.custom_additional_genome = ""} 
if (!params.custom_additional_gtf){params.custom_additional_gtf = ""} 
if (!params.run_FeatureCounts){params.run_FeatureCounts = ""} 
if (!params.mate){params.mate = ""} 
if (!params.bam_files){params.bam_files = ""} 
if (!params.run_gsea_DESeq2){params.run_gsea_DESeq2 = ""} 
if (!params.run_DESeq2){params.run_DESeq2 = ""} 
if (!params.run_limmaVoom){params.run_limmaVoom = ""} 
if (!params.run_gsea_LimmaVoom){params.run_gsea_LimmaVoom = ""} 
if (!params.compare_file){params.compare_file = ""} 
if (!params.groups_file){params.groups_file = ""} 
if (!params.run_Salmon){params.run_Salmon = ""} 
// Stage empty file to be used as an optional input where required
ch_empty_file_1 = file("$baseDir/.emptyfiles/NO_FILE_1", hidden:true)
ch_empty_file_2 = file("$baseDir/.emptyfiles/NO_FILE_2", hidden:true)
ch_empty_file_3 = file("$baseDir/.emptyfiles/NO_FILE_3", hidden:true)
ch_empty_file_4 = file("$baseDir/.emptyfiles/NO_FILE_4", hidden:true)

g_3_2_g0_58 = params.custom_additional_genome && file(params.custom_additional_genome, type: 'any').exists() ? file(params.custom_additional_genome, type: 'any') : ch_empty_file_1
g_4_3_g0_58 = params.custom_additional_gtf && file(params.custom_additional_gtf, type: 'any').exists() ? file(params.custom_additional_gtf, type: 'any') : ch_empty_file_2
Channel.value(params.run_FeatureCounts).set{g_5_0_g1_0}
Channel.value(params.mate).set{g_6_1_g_24}
if (params.bam_files){
Channel
	.fromFilePairs( params.bam_files,checkExists:true , size: params.mate == "single" ? 1 : params.mate == "pair" ? 2 : params.mate == "triple" ? 3 : params.mate == "quadruple" ? 4 : -1 ) 
	.set{g_8_0_g_24}
  } else {  
	g_8_0_g_24 = Channel.empty()
 }

Channel.value(params.run_gsea_DESeq2).set{g_9_2_g2_33}
Channel.value(params.run_DESeq2).set{g_10_3_g2_24}
Channel.value(params.run_limmaVoom).set{g_11_3_g2_25}
Channel.value(params.run_gsea_LimmaVoom).set{g_12_2_g2_41}
g_13_2_g2_25 = params.compare_file && file(params.compare_file, type: 'any').exists() ? file(params.compare_file, type: 'any') : ch_empty_file_2
g_13_2_g2_24 = params.compare_file && file(params.compare_file, type: 'any').exists() ? file(params.compare_file, type: 'any') : ch_empty_file_2
g_14_1_g2_25 = params.groups_file && file(params.groups_file, type: 'any').exists() ? file(params.groups_file, type: 'any') : ch_empty_file_1
g_14_1_g2_24 = params.groups_file && file(params.groups_file, type: 'any').exists() ? file(params.groups_file, type: 'any') : ch_empty_file_1
Channel.value(params.run_Salmon).set{g_23_4_g1_9}


process detect_library_type {

input:
 tuple val(name), file(bam)
 val mate

output:
 tuple val(name),file("bams/*")  ,emit:g_24_bamFile03_g1_9 
 env mateEnv  ,emit:g_24_mate10_g1_9 

container 'quay.io/biocontainers/samtools:1.19.2--h50ea8bc_1'

script:
	
"""
mkdir -p bams
count=\$(samtools view -c -f 0x001 "${bam}")
# Check if the file is paired-end or not
if [ "\$count" -eq 0 ]; then
    echo "The BAM file is not paired-end."
    mateEnv=single
else
    echo "The BAM file is paired-end."
    mateEnv=pair
fi
mv ${bam} bams/
"""
}

//* params.gtf =  ""  //* @input
//* params.genome =  ""  //* @input
//* params.commondb =  ""  //* @input
//* params.genome_source =  ""  //* @input
//* params.gtf_source =  ""  //* @input
//* params.commondb_source =  ""  //* @input @optional

def downFile(path, task){
	println workDir
    if (path.take(1).indexOf("/") == 0){
      target=path
      if (task.executor == "awsbatch" || task.executor == "google-batch") {
      	a=file(path)
    	fname = a.getName().toString()
    	target = "${workDir}/${fname}"
    	if (!file(target).exists()){
    		a.copyTo(workDir)
    	}
      }
    } else {
      a=file(path)
      fname = a.getName().toString()
      target = "${workDir}/${fname}"
      if (!file(target).exists()){
    		a.copyTo(workDir)
      } 
    }
    return target
}

def getLastName (str){
	if (str.indexOf("/") > -1){
		return  str.substring(str.lastIndexOf('/')+1,str.length())
	} 
	return ""
}

process Check_and_Build_Module_Check_Genome_GTF {


output:
 path "${newNameFasta}"  ,emit:g0_21_genome00_g0_58 
 path "${newNameGtf}"  ,emit:g0_21_gtfFile10_g0_57 

container 'quay.io/viascientific/pipeline_base_image:1.0'

when:
params.run_Download_Genomic_Sources == "yes"

script:
genomeSource = !file("${params.genome}").exists() ? params.genome_source : params.genome
genomeName = getLastName(genomeSource)

gtfSource = !file("${params.gtf}").exists() ? params.gtf_source : params.gtf
gtfName = getLastName(gtfSource)


newNameGtf = gtfName
newNameFasta = genomeName
if (gtfName.contains('.gz')) { newNameGtf =  newNameGtf - '.gz'  } 
if (genomeName.contains('.gz')) { newNameFasta =  newNameFasta - '.gz'  } 

runGzip = ""
if (gtfName.contains('.gz') || genomeName.contains('.gz')) {
    runGzip = "ls *.gz | xargs -i echo gzip -df {} | sh"
} 

slashCountGenome = params.genome_source.count("/")
cutDirGenome = slashCountGenome - 3;

slashCountGtf = params.gtf_source.count("/")
cutDirGtf = slashCountGtf - 3;

"""
if [ ! -e "${params.genome_source}" ] ; then
    echo "${params.genome_source} not found"
	if [[ "${params.genome_source}" =~ "s3" ]]; then
		echo "Downloading s3 path from ${params.genome_source}"
		aws s3 cp ${params.genome_source} ${workDir}/${genomeName} && ln -s ${workDir}/${genomeName} ${genomeName}
	elif [[ "${params.genome_source}" =~ "gs" ]]; then
		echo "Downloading gs path from ${params.genome_source}"
		gsutil cp  ${params.genome_source} ${genomeName}
	else
		echo "Downloading genome with wget"
		wget --no-check-certificate --secure-protocol=TLSv1 -l inf -nc -nH --cut-dirs=$cutDirGenome -R 'index.html*' -r --no-parent  ${params.genome_source}
	fi

else 
	ln -s ${params.genome_source} ${genomeName}
fi

if [ ! -e "${params.gtf_source}" ] ; then
    echo "${params.gtf_source} not found"
	if [[ "${params.gtf_source}" =~ "s3" ]]; then
		echo "Downloading s3 path from ${params.gtf_source}"
		aws s3 cp  ${params.gtf_source} ${workDir}/${gtfName} && ln -s ${workDir}/${gtfName} ${gtfName}
	elif [[ "${params.gtf_source}" =~ "gs" ]]; then
		echo "Downloading gs path from ${params.gtf_source}"
		gsutil cp  ${params.gtf_source} ${gtfName}
	else
		echo "Downloading gtf with wget"
		wget --no-check-certificate --secure-protocol=TLSv1 -l inf -nc -nH --cut-dirs=$cutDirGtf -R 'index.html*' -r --no-parent  ${params.gtf_source}
	fi

else 
	ln -s ${params.gtf_source} ${gtfName}
fi

$runGzip

"""




}


process Check_and_Build_Module_convert_gtf_attributes {

input:
 path gtf

output:
 path "out/${gtf}"  ,emit:g0_57_gtfFile01_g0_58 

when:
params.replace_geneID_with_geneName == "yes"

shell:
'''
#!/usr/bin/env perl 

## Replace gene_id column with gene_name column in the gtf file
## Also check if any transcript_id defined in multiple chromosomes.
system("mkdir out");

open(OUT1, ">out/!{gtf}");
open(OUT2, ">notvalid_!{gtf}");
my %transcipt;
my $file = "!{gtf}";
open IN, $file;
while( my $line = <IN>)  {
    chomp;
    @a=split("\\t",$line);
    @attr=split(";",$a[8]);
    my %h;
    for my $elem (@attr) {
        ($first, $rest) = split ' ', $elem, 2;
        $h{$first} = $rest.";";
    }
    my $geneId = "";
    my $transcript_id = "";
    if (exists $h{"gene_name"}){
        $geneId = $h{"gene_name"};
    } elsif (exists $h{"gene_id"}){
        $geneId = $h{"gene_id"};
    }
    if (exists $h{"transcript_id"}){
        $transcript_id = $h{"transcript_id"};
    } elsif (exists $h{"transcript_name"}){
        $transcript_id = $h{"transcript_name"};
    } elsif (exists $h{"gene_id"}){
        $transcript_id = $h{"gene_id"};
    }
    if ($geneId ne "" && $transcript_id ne ""){
        ## check if any transcript_id defined in multiple chromosomes.
        if (exists $transcipt{$transcript_id}){
             if ($transcipt{$transcript_id} ne $a[0]){
               print OUT2 "$transcript_id: $transcipt{$transcript_id} vs $a[0]\\n";
                next;
                }
        } else {
             $transcipt{$transcript_id} = $a[0];
        }
        $a[8]=join(" ",("gene_id",$geneId,"transcript_id",$transcript_id));
        print OUT1 join("\\t",@a), "\\n";
    }  else {
        print OUT2 "$line";
    }
}
close OUT1;
close OUT2;
close IN;
'''
}


process Check_and_Build_Module_Add_custom_seq_to_genome_gtf {

input:
 path genome
 path gtf
 path custom_fasta
 path custom_gtf

output:
 path "${genomeName}_custom.fa"  ,emit:g0_58_genome00_g0_52 
 path "${gtfName}_custom_sorted.gtf"  ,emit:g0_58_gtfFile10_g0_53 

container 'quay.io/viascientific/custom_sequence_to_genome_gtf:1.0'

when:
params.add_sequences_to_reference == "yes"

script:
genomeName = genome.baseName
gtfName = gtf.baseName
is_custom_genome_exists = custom_fasta.name.startsWith('NO_FILE') ? "False" : "True" 
is_custom_gtf_exists = custom_gtf.name.startsWith('NO_FILE') ? "False" : "True" 
"""
#!/usr/bin/env python 
import requests
import os
import pandas as pd
import re
import urllib
from Bio import SeqIO

def add_to_fasta(seq, sqid, out_name):
	new_line = '>' + sqid + '\\n' + seq + '\\n'
	with open(out_name + '.fa', 'a') as f:
		f.write(new_line)

def createCustomGtfFromFasta(fastaFile, outCustomGtfFile):

    fasta_sequences = SeqIO.parse(open(fastaFile),'fasta')
    with open(outCustomGtfFile, "w") as out_file:
        for fasta in fasta_sequences:
            name, sequence = fasta.id, str(fasta.seq)
            last = len(sequence)
            line1 = "{gene}\\tKNOWN\\tgene\\t{first}\\t{last}\\t.\\t+\\t.\\tgene_id \\"{gene}\\"; gene_version \\"1\\"; gene_type \\"protein_coding\\"; gene_source \\"KNOWN\\"; gene_name \\"{gene}\\"; gene_biotype \\"protein_coding\\"; gene_status \\"KNOWN\\"; level 1;".format(gene=name, first="1", last=last)
            line2 = "{gene}\\tKNOWN\\ttranscript\\t{first}\\t{last}\\t.\\t+\\t.\\tgene_id \\"{gene}\\"; gene_version \\"1\\"; transcript_id \\"{gene}_trans\\"; transcript_version \\"1\\"; gene_type \\"protein_coding\\"; gene_source \\"KNOWN\\"; transcript_source \\"KNOWN\\"; gene_status \\"KNOWN\\"; gene_name \\"{gene}\\"; gene_biotype \\"protein_coding\\"; transcript_type \\"protein_coding\\"; transcript_status \\"KNOWN\\"; transcript_name \\"{gene}_1\\"; level 1; tag \\"basic\\"; transcript_biotype \\"protein_coding\\"; transcript_support_level \\"1\\";".format(gene=name, first="1", last=last)
            line3 = "{gene}\\tKNOWN\\texon\\t{first}\\t{last}\\t.\\t+\\t.\\tgene_id \\"{gene}\\"; gene_version \\"1\\"; transcript_id \\"{gene}_trans\\"; transcript_version \\"1\\"; exon_number 1; gene_type \\"protein_coding\\"; gene_source \\"KNOWN\\"; transcript_source \\"KNOWN\\"; gene_status \\"KNOWN\\"; gene_name \\"{gene}\\"; gene_biotype \\"protein_coding\\"; transcript_type \\"protein_coding\\"; transcript_status \\"KNOWN\\"; transcript_biotype \\"protein_coding\\"; transcript_name \\"{gene}_1\\"; exon_number 1; exon_id \\"{gene}.1\\"; level 1; tag \\"basic\\"; transcript_support_level \\"1\\";".format(gene=name, first="1", last=last)
            out_file.write("{}\\n{}\\n{}\\n".format(line1, line2, line3))

	
os.system('cp ${genomeName}.fa ${genomeName}_custom.fa')  
os.system('cp ${gtfName}.gtf ${gtfName}_custom.gtf')  

if ${is_custom_genome_exists}:
	os.system("tr -d '\\r' < ${custom_fasta} > ${custom_fasta}_tmp && rm ${custom_fasta} && mv ${custom_fasta}_tmp ${custom_fasta}")
	os.system('cat ${custom_fasta} >> ${genomeName}_custom.fa')
	if ${is_custom_gtf_exists}:
		os.system("tr -d '\\r' < ${custom_gtf} > ${custom_gtf}_tmp && rm ${custom_gtf} && mv ${custom_gtf}_tmp ${custom_gtf}")
		os.system("mv ${custom_gtf} ${custom_fasta}.gtf")
	else:
		createCustomGtfFromFasta("${custom_fasta}", "${custom_fasta}.gtf")
	os.system('cat ${custom_fasta}.gtf >> ${gtfName}_custom.gtf')

	
os.system('samtools faidx ${genomeName}_custom.fa')
os.system('igvtools sort ${gtfName}_custom.gtf ${gtfName}_custom_sorted.gtf')
os.system('igvtools index ${gtfName}_custom_sorted.gtf')

"""
}

//* params.gtf2bed_path =  ""  //* @input
//* params.bed =  ""  //* @input

process Check_and_Build_Module_Check_BED12 {

input:
 path gtf

output:
 path "${gtfName}.bed"  ,emit:g0_53_bed03_g0_54 

container "${ params.IMAGE_BASE ? "${params.IMAGE_BASE}/rnaseq:4.0" : "quay.io/viascientific/rnaseq:4.0" }"

when:
params.run_Download_Genomic_Sources == "yes"

script:
gtfName  = gtf.baseName
beddir = ""
if (params.bed.indexOf('/') > -1){
	beddir  = params.bed.substring(0, params.bed.lastIndexOf('/')) 
}
"""

if [ ! -e "${params.bed}" ] ; then
    echo "${params.bed} not found"
    perl ${params.gtf2bed_path} $gtf > ${gtfName}.bed
else 
	cp -n ${params.bed} ${gtfName}.bed
fi
if [ "${beddir}" != "" ] ; then
	mkdir -p ${beddir}
	cp -n ${gtfName}.bed ${params.bed} 
fi
"""




}

//* params.gtf2bed_path =  ""  //* @input
//* params.genome_sizes =  ""  //* @input

process Check_and_Build_Module_Check_chrom_sizes_and_index {

input:
 path genome

output:
 path "${genomeName}.chrom.sizes"  ,emit:g0_52_genomeSizes02_g0_54 

when:
params.run_Download_Genomic_Sources == "yes"

script:
genomeName  = genome.baseName
genome_sizes_dir = ""
if (params.genome_sizes.indexOf('/') > -1){
	genome_sizes_dir  = params.genome_sizes.substring(0, params.genome_sizes.lastIndexOf('/')) 
}

"""
if [ ! -e "${params.genome_sizes}" ] ; then
    echo "${params.genome_sizes} not found"
    cat ${genome} | awk '\$0 ~ ">" {print c; c=0;printf substr(\$1,2,100) "\\t"; } \$0 !~ ">" {c+=length(\$0);} END { print c; }' > ${genomeName}.chrom.sizes
    ##clean first empty line
    sed -i '1{/^\$/d}' ${genomeName}.chrom.sizes
    if [ "${genome_sizes_dir}" != "" ] ; then
    	mkdir -p ${genome_sizes_dir}
		cp -n ${genomeName}.chrom.sizes ${params.genome_sizes} 
	fi
else 
	cp ${params.genome_sizes} ${genomeName}.chrom.sizes
fi

"""




}


process Check_and_Build_Module_check_files {

input:
 path gtf
 path genome
 path genomeSizes
 path bed

output:
 path "*/${gtf2}" ,optional:true  ,emit:g0_54_gtfFile01_g1_9 
 path "*/${genome2}" ,optional:true  ,emit:g0_54_genome12_g1_9 
 path "*/${genomeSizes2}" ,optional:true  ,emit:g0_54_genomeSizes22 
 path "*/${bed2}" ,optional:true  ,emit:g0_54_bed33 

container 'quay.io/viascientific/pipeline_base_image:1.0'
stageInMode 'copy'

script:
(cmd1, gtf2) = pathChecker(gtf, params.gtf, "file")
(cmd2, genome2) = pathChecker(genome, params.genome, "file")
(cmd3, genomeSizes2) = pathChecker(genomeSizes, params.genome_sizes, "file")
(cmd4, bed2) = pathChecker(bed, params.bed, "file")
"""
$cmd1
$cmd2
$cmd3
$cmd4
"""
}

//* @style @array:{run_name,run_parameters} @multicolumn:{run_name,run_parameters}

process Bam_Quantify_Module_featureCounts_Prep {

input:
 val run_featureCounts

output:
 val run_params  ,emit:g1_0_run_parameters02_g1_1 

when:
run_featureCounts == "yes"

script:
run_name = params.Bam_Quantify_Module_featureCounts_Prep.run_name
run_parameters = params.Bam_Quantify_Module_featureCounts_Prep.run_parameters
sense_antisense = params.Bam_Quantify_Module_featureCounts_Prep.sense_antisense

//define run_name and run_parameters in map item and push into run_params array
run_params = []
for (i = 0; i < run_parameters.size(); i++) {
   map = [:]
   map["run_name"] = run_name[i].replaceAll(" ","_").replaceAll(",","_").replaceAll(";","_").replaceAll("'","_").replaceAll('"',"_")
   map["run_parameters"] = run_parameters[i]
   run_params[i] = map
}
templateRunParams = run_parameters[0] ? run_parameters[0] : "-g gene_id -s 0 -Q 20 -T 2 -B -d 50 -D 1000 -C --fracOverlap 0 --minOverlap 1"
if (sense_antisense == "Yes"){
   map = [:]
   map["run_name"] = "gene_id_forward_expression"
   map["run_parameters"] = templateRunParams.replaceAll("transcript_id","gene_id").replaceAll("-s 0","-s 1").replaceAll("-s 2","-s 1")
   run_params.push(map)
   map = [:]
   map["run_name"] = "gene_id_reverse_expression"
   map["run_parameters"] = templateRunParams.replaceAll("transcript_id","gene_id").replaceAll("-s 0","-s 2").replaceAll("-s 1","-s 2")
   run_params.push(map)
   map = [:]
   map["run_name"] = "transcript_id_forward_expression"
   map["run_parameters"] = templateRunParams.replaceAll("gene_id","transcript_id").replaceAll("-s 0","-s 1").replaceAll("-s 2","-s 1")
   run_params.push(map)
   map = [:]
   map["run_name"] = "transcript_id_reverse_expression"
   map["run_parameters"] = templateRunParams.replaceAll("gene_id","transcript_id").replaceAll("-s 0","-s 2").replaceAll("-s 1","-s 2")
   run_params.push(map)
}
"""
"""

}

//* params.gtf =  ""  //* @input


process Bam_Quantify_Module_featureCounts {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*$/) "featureCounts/$filename"}
input:
 tuple val(name), file(bam)
 val paired
 each run_params
 path gtf

output:
 path "*"  ,emit:g1_1_outputFileTSV00_g1_2 

container 'quay.io/biocontainers/subread:1.6.4--h84994c4_1'

script:
pairText = ""
if (paired == "pair"){
    pairText = "-p"
}

run_name = run_params["run_name"] 
run_parameters = run_params["run_parameters"] 

"""
featureCounts ${pairText} ${run_parameters} -a ${gtf} -o ${name}@${run_name}@fCounts.txt ${bam}
## remove first line
sed -i '1d' ${name}@${run_name}@fCounts.txt

"""
}

//* autofill
//* platform
//* platform
//* autofill

process Bam_Quantify_Module_featureCounts_summary {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*_featureCounts.tsv$/) "featureCounts_summary/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*_featureCounts.sum.tsv$/) "featureCounts_details/$filename"}
input:
 path featureCountsOut

output:
 path "*_featureCounts.tsv"  ,emit:g1_2_outputFile00_g2_25 
 path "*_featureCounts.sum.tsv"  ,emit:g1_2_outFileTSV11 

shell:
'''
#!/usr/bin/env perl

# Step 1: Merge count files
my %tf = ( expected_count => 6 );
my @run_name=();
chomp(my $contents = `ls *@fCounts.txt`);
my @files = split(/[\\n]+/, $contents);
foreach my $file (@files){
    $file=~/(.*)\\@(.*)\\@fCounts\\.txt/;
    my $runname = $2;
    push(@run_name, $runname) unless grep{$_ eq $runname} @run_name;
}


my @expectedCount_ar = ("expected_count");
for($l = 0; $l <= $#run_name; $l++) {
    my $runName = $run_name[$l];
    for($ll = 0; $ll <= $#expectedCount_ar; $ll++) {
        my $expectedCount = $expectedCount_ar[$ll];
    
        my @a=();
        my %b=();
        my %c=();
        my $i=0;
        chomp(my $contents = `ls *\\@${runName}\\@fCounts.txt`);
        my @files = split(/[\\n]+/, $contents);
        foreach my $file (@files){
        $i++;
        $file=~/(.*)\\@${runName}\\@fCounts\\.txt/;
        my $libname = $1; 
        $a[$i]=$libname;
        open IN, $file;
            $_=<IN>;
            while(<IN>){
                my @v=split; 
                $b{$v[0]}{$i}=$v[$tf{$expectedCount}];
                $c{$v[0]}=$v[5]; #length column
            }
            close IN;
        }
        my $outfile="$runName"."_featureCounts.tsv";
        open OUT, ">$outfile";
        if ($runName eq "transcript_id") {
            print OUT "transcript\tlength";
        } else {
            print OUT "gene\tlength";
        }
    
        for(my $j=1;$j<=$i;$j++) {
            print OUT "\t$a[$j]";
        }
        print OUT "\n";
    
        foreach my $key (keys %b) {
            print OUT "$key\t$c{$key}";
            for(my $j=1;$j<=$i;$j++){
                print OUT "\t$b{$key}{$j}";
            }
            print OUT "\n";
        }
        close OUT;
         
    }
}


	

# Step 2: Merge summary files
for($l = 0; $l <= $#run_name; $l++) {
    my $runName = $run_name[$l];
    my @a=();
    my %b=();
    my $i=0;
    chomp(my $contents = `ls *\\@${runName}\\@fCounts.txt.summary`);
    my @files = split(/[\\n]+/, $contents);
    foreach my $file (@files){
        $i++;
        $file=~/(.*)\\@${runName}\\@fCounts\\.txt\\.summary/;
        my $libname = $1; 
        $a[$i]=$libname;
        open IN, $file;
        $_=<IN>;
        while(<IN>){
            my @v=split; 
            $b{$v[0]}{$i}=$v[1];
        }
        close IN;
    }
    my $outfile="$runName"."_featureCounts.sum.tsv";
    open OUT, ">$outfile";
    print OUT "criteria";
    for(my $j=1;$j<=$i;$j++) {
        print OUT "\t$a[$j]";
    }
    print OUT "\n";
    
    foreach my $key (keys %b) {
        print OUT "$key";
        for(my $j=1;$j<=$i;$j++){
            print OUT "\t$b{$key}{$j}";
        }
        print OUT "\n";
    }
    close OUT;
}

'''
}

//* params.salmon_index =  ""  //* @input
//* params.genome_sizes =  ""  //* @input
//* params.gtf =  ""  //* @input
//* @style @multicolumn:{fragment_length,standard_deviation} @condition:{single_or_paired_end_reads="single", fragment_length,standard_deviation}, {single_or_paired_end_reads="pair"}


//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 4
    $MEMORY = 20 
}
//* platform
//* platform
//* autofill


process Bam_Quantify_Module_salmon_bam_quant {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /salmon_${name}$/) "salmon_bam_count/$filename"}
input:
 val mate
 path gtf
 path genome
 tuple val(name), file(bam)
 val runSalmonBamCount

output:
 path "salmon_${name}"  ,emit:g1_9_outputDir00_g1_14 

container 'quay.io/viascientific/salmon:1.0'

when:
runSalmonBamCount == "yes"

script:
salmon_parameters = params.Bam_Quantify_Module_salmon_bam_quant.salmon_parameters
libType = params.Bam_Quantify_Module_salmon_bam_quant.libType
//. strandedness = meta.single_end ? 'U' : 'IU'
//     if (meta.strandedness == 'forward') {
//         strandedness = meta.single_end ? 'SF' : 'ISF'
//     } else if (meta.strandedness == 'reverse') {
//         strandedness = meta.single_end ? 'SR' : 'ISR'
"""
# filter_gtf_for_genes_in_genome.py --gtf ${gtf} --fasta ${genome} -o genome_filtered_genes.gtf
gffread -F -w transcripts_raw.fa -g ${genome} ${gtf}
cut -d ' ' -f1 transcripts_raw.fa > transcripts.fa
salmon quant -t transcripts.fa --threads $task.cpus --libType=$libType -a $bam  $salmon_parameters  -o salmon_${name} 2> ${name}_error.log



if [ -f salmon_${name}/quant.sf ]; then
  mv salmon_${name}/quant.sf  salmon_${name}/abundance_isoforms.tsv
fi


"""

}

//* params.gtf =  ""  //* @input

//* autofill
//* platform
//* platform
//* autofill

process Bam_Quantify_Module_Salmon_transcript_to_gene_count {

input:
 path outDir
 path gtf

output:
 path newoutDir  ,emit:g1_14_outputDir00_g1_15 

shell:
newoutDir = "genes_" + outDir
'''
#!/usr/bin/env perl
use strict;
use Getopt::Long;
use IO::File;
use Data::Dumper;

my $gtf_file = "!{gtf}";
my $transcript_matrix_in = "!{outDir}/abundance_isoforms.tsv";
my $transcript_matrix_out = "!{outDir}/abundance_genes.tsv";
open(IN, "<$gtf_file") or die "Can't open $gtf_file.\\n";
my %all_genes; # save gene_id of transcript_id
while(<IN>){
  next if(/^##/); #ignore header
  chomp;
  my %attribs = ();
  my ($chr, $source, $type, $start, $end, $score,
    $strand, $phase, $attributes) = split("\\t");
  my @add_attributes = split(";", $attributes);
  # store ids and additional information in second hash
  foreach my $attr ( @add_attributes ) {
     next unless $attr =~ /^\\s*(.+)\\s(.+)$/;
     my $c_type  = $1;
     my $c_value = $2;
     $c_value =~ s/\\"//g;
     if($c_type  && $c_value){
       if(!exists($attribs{$c_type})){
         $attribs{$c_type} = [];
       }
       push(@{ $attribs{$c_type} }, $c_value);
     }
  }
  #work with the information from the two hashes...
  if(exists($attribs{'transcript_id'}->[0]) && exists($attribs{'gene_id'}->[0])){
    if(!exists($all_genes{$attribs{'transcript_id'}->[0]})){
        $all_genes{$attribs{'transcript_id'}->[0]} = $attribs{'gene_id'}->[0];
    }
  } 
}


# print Dumper \\%all_genes;

#Parse the salmon input file, determine gene IDs for each transcript, and calculate sum TPM values
my %gene_exp;
my %gene_length;
my %samples;
my $ki_fh = IO::File->new($transcript_matrix_in, 'r');
my $header = '';
my $h = 0;
while (my $ki_line = $ki_fh->getline) {
  $h++;
  chomp($ki_line);
  my @ki_entry = split("\\t", $ki_line);
  my $s = 0;
  if ($h == 1){
    $header = $ki_line;
    my $first_col = shift @ki_entry;
    my $second_col = shift @ki_entry;
    foreach my $sample (@ki_entry){
      $s++;
      $samples{$s}{name} = $sample;
    }
    next;
  }
  my $trans_id = shift @ki_entry;
  my $length = shift @ki_entry;
  my $gene_id;
  if ($all_genes{$trans_id}){
    $gene_id = $all_genes{$trans_id};
  }elsif($trans_id =~ /ERCC/){
    $gene_id = $trans_id;
  }else{
    print "\\n\\nCould not identify gene id from trans id: $trans_id\\n\\n";
  }

  $s = 0;
  foreach my $value (@ki_entry){
    $s++;
    $gene_exp{$gene_id}{$s} += $value;
  }
  if ($gene_length{$gene_id}){
    $gene_length{$gene_id} = $length if ($length > $gene_length{$gene_id});
  }else{
    $gene_length{$gene_id} = $length;
  }

}
$ki_fh->close;

my $ko_fh = IO::File->new($transcript_matrix_out, 'w');
unless ($ko_fh) { die('Failed to open file: '. $transcript_matrix_out); }

print $ko_fh "$header\\n";
foreach my $gene_id (sort {$a cmp $b} keys %gene_exp){
  print $ko_fh "$gene_id\\t$gene_length{$gene_id}\\t";
  my @vals;
  foreach my $s (sort {$a <=> $b} keys %samples){
     push(@vals, $gene_exp{$gene_id}{$s});
  }
  my $val_string = join("\\t", @vals);
  print $ko_fh "$val_string\\n";
}


$ko_fh->close;
if (checkFile("!{outDir}")){
	rename ("!{outDir}", "!{newoutDir}");
}

sub checkFile {
    my ($file) = @_;
    print "$file\\n";
    return 1 if ( -e $file );
    return 0;
}

'''
}

//* params.gtf =  ""  //* @input

//* autofill
//* platform
//* platform
//* autofill

process Bam_Quantify_Module_Salmon_Summary {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*.tsv$/) "salmon_bam_count_summary/$filename"}
input:
 path salmonOut
 path gtf

output:
 path "*.tsv"  ,emit:g1_15_outputFile00 

shell:
'''
#!/usr/bin/env perl
use Data::Dumper;
use strict;

### Parse gtf file
my $gtf_file = "!{gtf}";
open(IN, "<$gtf_file") or die "Can't open $gtf_file.\\n";
my %all_genes; # save gene_id of transcript_id
my %all_trans; # map transcript_id of genes
while(<IN>){
  next if(/^##/); #ignore header
  chomp;
  my %attribs = ();
  my ($chr, $source, $type, $start, $end, $score,
    $strand, $phase, $attributes) = split("\\t");
  my @add_attributes = split(";", $attributes);
  # store ids and additional information in second hash
  foreach my $attr ( @add_attributes ) {
     next unless $attr =~ /^\\s*(.+)\\s(.+)$/;
     my $c_type  = $1;
     my $c_value = $2;
     $c_value =~ s/\\"//g;
     if($c_type  && $c_value){
       if(!exists($attribs{$c_type})){
         $attribs{$c_type} = [];
       }
       push(@{ $attribs{$c_type} }, $c_value);
     }
  }
  #work with the information from the two hashes...
  if(exists($attribs{'transcript_id'}->[0]) && exists($attribs{'gene_id'}->[0])){
    if(!exists($all_genes{$attribs{'transcript_id'}->[0]})){
        $all_genes{$attribs{'transcript_id'}->[0]} = $attribs{'gene_id'}->[0];
    }
    if(!exists($all_trans{$attribs{'gene_id'}->[0]})){
        $all_trans{$attribs{'gene_id'}->[0]} = $attribs{'transcript_id'}->[0];
    } else {
    	if (index($all_trans{$attribs{'gene_id'}->[0]}, $attribs{'transcript_id'}->[0]) == -1) {
			$all_trans{$attribs{'gene_id'}->[0]} = $all_trans{$attribs{'gene_id'}->[0]} . "," .$attribs{'transcript_id'}->[0];
		}
    	
    }
  } 
}


print Dumper \\%all_trans;



#### Create summary table

my %tf = (
        expected_count => 4,
        tpm => 3
    );

my $indir = $ENV{'PWD'};
my $outdir = $ENV{'PWD'};

my @gene_iso_ar = ("genes","isoforms");
my @tpm_fpkm_expectedCount_ar = ("expected_count", "tpm");
for(my $l = 0; $l <= $#gene_iso_ar; $l++) {
    my $gene_iso = $gene_iso_ar[$l];
    for(my $ll = 0; $ll <= $#tpm_fpkm_expectedCount_ar; $ll++) {
        my $tpm_fpkm_expectedCount = $tpm_fpkm_expectedCount_ar[$ll];

        opendir D, $indir or die "Could not open $indir\\n";
        my @alndirs = sort { $a cmp $b } grep /^genes_salmon_/, readdir(D);
        closedir D;
    
        my @a=();
        my %b=();
        my %c=();
        my $i=0;
        foreach my $d (@alndirs){ 
            my $dir = "${indir}/$d";
            print $d."\\n";
            my $libname=$d;
            $libname=~s/genes_salmon_//;
            $i++;
            $a[$i]=$libname;
            open IN,"${dir}/abundance_${gene_iso}.tsv";
            $_=<IN>;
            while(<IN>)
            {
                my @v=split; 
                # $v[0] -> transcript_id
                # $all_genes{$v[0]} -> $gene_id
                if ($gene_iso eq "isoforms"){
                	$c{$v[0]}=$all_genes{$v[0]};
                } elsif ($gene_iso eq "genes"){
                	$c{$v[0]}=$all_trans{$v[0]};
                } 
                $b{$v[0]}{$i}=$v[$tf{$tpm_fpkm_expectedCount}];
                 
            }
            close IN;
        }
        my $outfile="${indir}/"."$gene_iso"."_expression_"."$tpm_fpkm_expectedCount".".tsv";
        open OUT, ">$outfile";
        if ($gene_iso ne "isoforms") {
            print OUT "gene\\ttranscript";
        } else {
            print OUT "transcript\\tgene";
        }
    
        for(my $j=1;$j<=$i;$j++) {
            print OUT "\\t$a[$j]";
        }
        print OUT "\\n";
    
        foreach my $key (keys %b) {
            print OUT "$key\\t$c{$key}";
            for(my $j=1;$j<=$i;$j++){
                print OUT "\\t$b{$key}{$j}";
            }
            print OUT "\\n";
        }
        close OUT;
    }
}

'''
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 5
    $MEMORY = 30 
}
//* platform
//* platform
//* autofill

process DE_module_Prepare_DESeq2 {

input:
 path counts
 path groups_file
 path compare_file
 val run_DESeq2

output:
 path "DE_reports"  ,emit:g2_24_outputFile00_g2_37 
 val "_des"  ,emit:g2_24_postfix10_g2_33 
 path "DE_reports/outputs/*_all_deseq2_results.tsv"  ,emit:g2_24_outputFile21_g2_33 

container 'quay.io/viascientific/de_module:4.0'
stageOutMode 'copy'

when:
run_DESeq2 == 'yes'

script:

feature_type = params.DE_module_Prepare_DESeq2.feature_type

countsFile = ""
listOfFiles = counts.toString().split(" ")
if (listOfFiles.size() > 1){
	countsFile = listOfFiles[0]
	for(item in listOfFiles){
    	if (feature_type.equals('gene') && item.startsWith("gene") && item.toLowerCase().indexOf("tpm") < 0) {
    		countsFile = item
    		break;
    	} else if (feature_type.equals('transcript') && (item.startsWith("isoforms") || item.startsWith("transcript")) && item.toLowerCase().indexOf("tpm") < 0) {
    		countsFile = item
    		break;	
    	}
	}
} else {
	countsFile = counts
}

include_distribution = params.DE_module_Prepare_DESeq2.include_distribution
include_all2all = params.DE_module_Prepare_DESeq2.include_all2all
include_pca = params.DE_module_Prepare_DESeq2.include_pca

filter_type = params.DE_module_Prepare_DESeq2.filter_type
min_count = params.DE_module_Prepare_DESeq2.min_count
min_samples = params.DE_module_Prepare_DESeq2.min_samples
min_counts_per_sample = params.DE_module_Prepare_DESeq2.min_counts_per_sample
excluded_events = params.DE_module_Prepare_DESeq2.excluded_events

include_batch_correction = params.DE_module_Prepare_DESeq2.include_batch_correction
batch_correction_column = params.DE_module_Prepare_DESeq2.batch_correction_column
batch_correction_group_column = params.DE_module_Prepare_DESeq2.batch_correction_group_column
batch_normalization_algorithm = params.DE_module_Prepare_DESeq2.batch_normalization_algorithm

transformation = params.DE_module_Prepare_DESeq2.transformation
pca_color = params.DE_module_Prepare_DESeq2.pca_color
pca_shape = params.DE_module_Prepare_DESeq2.pca_shape
pca_fill = params.DE_module_Prepare_DESeq2.pca_fill
pca_transparency = params.DE_module_Prepare_DESeq2.pca_transparency
pca_label = params.DE_module_Prepare_DESeq2.pca_label

include_deseq2 = params.DE_module_Prepare_DESeq2.include_deseq2
input_mode = params.DE_module_Prepare_DESeq2.input_mode
design = params.DE_module_Prepare_DESeq2.design
fitType = params.DE_module_Prepare_DESeq2.fitType
use_batch_corrected_in_DE = params.DE_module_Prepare_DESeq2.use_batch_corrected_in_DE
apply_shrinkage = params.DE_module_Prepare_DESeq2.apply_shrinkage
shrinkage_type = params.DE_module_Prepare_DESeq2.shrinkage_type
include_volcano = params.DE_module_Prepare_DESeq2.include_volcano
include_ma = params.DE_module_Prepare_DESeq2.include_ma
include_heatmap = params.DE_module_Prepare_DESeq2.include_heatmap

padj_significance_cutoff = params.DE_module_Prepare_DESeq2.padj_significance_cutoff
fc_significance_cutoff = params.DE_module_Prepare_DESeq2.fc_significance_cutoff
padj_floor = params.DE_module_Prepare_DESeq2.padj_floor
fc_ceiling = params.DE_module_Prepare_DESeq2.fc_ceiling

convert_names = params.DE_module_Prepare_DESeq2.convert_names
count_file_names = params.DE_module_Prepare_DESeq2.count_file_names
converted_name = params.DE_module_Prepare_DESeq2.converted_name
org_db = params.DE_module_Prepare_DESeq2.org_db
num_labeled = params.DE_module_Prepare_DESeq2.num_labeled
highlighted_genes = params.DE_module_Prepare_DESeq2.highlighted_genes
include_volcano_highlighted = params.DE_module_Prepare_DESeq2.include_volcano_highlighted
include_ma_highlighted = params.DE_module_Prepare_DESeq2.include_ma_highlighted

//* @style @condition:{convert_names="true", count_file_names, converted_name, org_db},{convert_names="false"},{include_batch_correction="true", batch_correction_column, batch_correction_group_column, batch_normalization_algorithm, use_batch_corrected_in_DE},{include_batch_correction="false"},{include_deseq2="true", design, fitType, apply_shrinkage, shrinkage_type, include_volcano, include_ma, include_heatmap, padj_significance_cutoff, fc_significance_cutoff, padj_floor, fc_ceiling, convert_names, count_file_names, converted_name, org_db, num_labeled, highlighted_genes},{include_deseq2="false"},{apply_shrinkage="true", shrinkage_type},{apply_shrinkage="false"},{include_pca="true", transformation, pca_color, pca_shape, pca_fill, pca_transparency, pca_label},{include_pca="false"} @multicolumn:{include_distribution, include_all2all, include_pca},{filter_type, min_count, min_samples, min_counts_per_sample},{include_batch_correction, batch_correction_column, batch_correction_group_column, batch_normalization_algorithm},{design, fitType, use_batch_corrected_in_DE, apply_shrinkage, shrinkage_type},{pca_color, pca_shape, pca_fill, pca_transparency, pca_label},{padj_significance_cutoff, fc_significance_cutoff, padj_floor, fc_ceiling},{convert_names, count_file_names, converted_name, org_db},{include_volcano, include_ma, include_heatmap}{include_volcano_highlighted,include_ma_highlighted} 

include_distribution = include_distribution == 'true' ? 'TRUE' : 'FALSE'
include_all2all = include_all2all == 'true' ? 'TRUE' : 'FALSE'
include_pca = include_pca == 'true' ? 'TRUE' : 'FALSE'
include_batch_correction = include_batch_correction == 'true' ? 'TRUE' : 'FALSE'
include_deseq2 = include_deseq2 == 'true' ? 'TRUE' : 'FALSE'
use_batch_corrected_in_DE = use_batch_corrected_in_DE  == 'true' ? 'TRUE' : 'FALSE'
apply_shrinkage = apply_shrinkage == 'true' ? 'TRUE' : 'FALSE'
convert_names = convert_names == 'true' ? 'TRUE' : 'FALSE'
include_ma = include_ma == 'true' ? 'TRUE' : 'FALSE'
include_volcano = include_volcano == 'true' ? 'TRUE' : 'FALSE'
include_heatmap = include_heatmap == 'true' ? 'TRUE' : 'FALSE'

excluded_events = excluded_events.replace("\n", " ").replace(',', ' ')

pca_color_arg = pca_color.equals('') ? '' : '--pca-color ' + pca_color
pca_shape_arg = pca_shape.equals('') ? '' : '--pca-shape ' + pca_shape
pca_fill_arg = pca_fill.equals('') ? '' : '--pca-fill ' + pca_fill
pca_transparency_arg = pca_transparency.equals('') ? '' : '--pca-transparency ' + pca_transparency
pca_label_arg = pca_label.equals('') ? '' : '--pca-label ' + pca_label

highlighted_genes = highlighted_genes.replace("\n", " ").replace(',', ' ')

excluded_events_arg = excluded_events.equals('') ? '' : '--excluded-events ' + excluded_events
highlighted_genes_arg = highlighted_genes.equals('') ? '' : '--highlighted-genes ' + highlighted_genes
include_ma_highlighted = include_ma_highlighted == 'true' ? 'TRUE' : 'FALSE'
include_volcano_highlighted = include_volcano_highlighted == 'true' ? 'TRUE' : 'FALSE'

threads = task.cpus

"""
mkdir reports
mkdir inputs
mkdir outputs
cp ${groups_file} inputs/${groups_file}
cp ${compare_file} inputs/${compare_file}
cp ${countsFile} inputs/${countsFile}
cp inputs/${groups_file} inputs/.de_metadata.txt
cp inputs/${compare_file} inputs/.comparisons.tsv

prepare_DESeq2.py \
--counts inputs/${countsFile} --groups inputs/${groups_file} --comparisons inputs/${compare_file} --feature-type ${feature_type} \
--include-distribution ${include_distribution} --include-all2all ${include_all2all} --include-pca ${include_pca} \
--filter-type ${filter_type} --min-counts-per-event ${min_count} --min-samples-per-event ${min_samples} --min-counts-per-sample ${min_counts_per_sample} \
--transformation ${transformation} ${pca_color_arg} ${pca_shape_arg} ${pca_fill_arg} ${pca_transparency_arg} ${pca_label_arg} \
--include-batch-correction ${include_batch_correction} --batch-correction-column ${batch_correction_column} --batch-correction-group-column ${batch_correction_group_column} --batch-normalization-algorithm ${batch_normalization_algorithm} \
--include-DESeq2 ${include_deseq2} --input-mode ${input_mode} --design '${design}' --fitType ${fitType} --use-batch-correction-in-DE ${use_batch_corrected_in_DE} --apply-shrinkage ${apply_shrinkage} --shrinkage-type ${shrinkage_type} \
--include-volcano ${include_volcano} --include-ma ${include_ma} --include-heatmap ${include_heatmap} \
--padj-significance-cutoff ${padj_significance_cutoff} --fc-significance-cutoff ${fc_significance_cutoff} --padj-floor ${padj_floor} --fc-ceiling ${fc_ceiling} \
--convert-names ${convert_names} --count-file-names ${count_file_names} --converted-names ${converted_name} --org-db ${org_db} --num-labeled ${num_labeled} \
${highlighted_genes_arg} --include-volcano-highlighted ${include_volcano_highlighted} --include-ma-highlighted ${include_ma_highlighted} \
${excluded_events_arg} \
--threads ${threads}

mkdir DE_reports
mv *.Rmd DE_reports
mv *.html DE_reports
mv inputs DE_reports/
mv outputs DE_reports/
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 5
    $MEMORY = 30 
}
//* platform
//* platform
//* autofill

process DE_module_Prepare_LimmaVoom {

input:
 path counts
 path groups_file
 path compare_file
 val run_limmaVoom

output:
 path "DE_reports"  ,emit:g2_25_outputFile00_g2_39 
 val "_lv"  ,emit:g2_25_postfix10_g2_41 
 path "DE_reports/outputs/*_all_limmaVoom_results.tsv"  ,emit:g2_25_outputFile21_g2_41 

container 'quay.io/viascientific/de_module:4.0'

when:
run_limmaVoom == 'yes'

script:

feature_type = params.DE_module_Prepare_LimmaVoom.feature_type

countsFile = ""
listOfFiles = counts.toString().split(" ")
if (listOfFiles.size() > 1){
	countsFile = listOfFiles[0]
	for(item in listOfFiles){
    	if (feature_type.equals('gene') && item.startsWith("gene") && item.toLowerCase().indexOf("tpm") < 0) {
    		countsFile = item
    		break;
    	} else if (feature_type.equals('transcript') && (item.startsWith("isoforms") || item.startsWith("transcript")) && item.toLowerCase().indexOf("tpm") < 0) {
    		countsFile = item
    		break;	
    	}
	}
} else {
	countsFile = counts
}

include_distribution = params.DE_module_Prepare_LimmaVoom.include_distribution
include_all2all = params.DE_module_Prepare_LimmaVoom.include_all2all
include_pca = params.DE_module_Prepare_LimmaVoom.include_pca

filter_type = params.DE_module_Prepare_LimmaVoom.filter_type
min_count = params.DE_module_Prepare_LimmaVoom.min_count
min_samples = params.DE_module_Prepare_LimmaVoom.min_samples
min_counts_per_sample = params.DE_module_Prepare_LimmaVoom.min_counts_per_sample
excluded_events = params.DE_module_Prepare_LimmaVoom.excluded_events

include_batch_correction = params.DE_module_Prepare_LimmaVoom.include_batch_correction
batch_correction_column = params.DE_module_Prepare_LimmaVoom.batch_correction_column
batch_correction_group_column = params.DE_module_Prepare_LimmaVoom.batch_correction_group_column
batch_normalization_algorithm = params.DE_module_Prepare_LimmaVoom.batch_normalization_algorithm

transformation = params.DE_module_Prepare_LimmaVoom.transformation
pca_color = params.DE_module_Prepare_LimmaVoom.pca_color
pca_shape = params.DE_module_Prepare_LimmaVoom.pca_shape
pca_fill = params.DE_module_Prepare_LimmaVoom.pca_fill
pca_transparency = params.DE_module_Prepare_LimmaVoom.pca_transparency
pca_label = params.DE_module_Prepare_LimmaVoom.pca_label

include_limma = params.DE_module_Prepare_LimmaVoom.include_limma
use_batch_corrected_in_DE = params.DE_module_Prepare_LimmaVoom.use_batch_corrected_in_DE
normalization_method = params.DE_module_Prepare_LimmaVoom.normalization_method
logratioTrim = params.DE_module_Prepare_LimmaVoom.logratioTrim
sumTrim = params.DE_module_Prepare_LimmaVoom.sumTrim
Acutoff = params.DE_module_Prepare_LimmaVoom.Acutoff
doWeighting = params.DE_module_Prepare_LimmaVoom.doWeighting
p = params.DE_module_Prepare_LimmaVoom.p
include_volcano = params.DE_module_Prepare_LimmaVoom.include_volcano
include_ma = params.DE_module_Prepare_LimmaVoom.include_ma
include_heatmap = params.DE_module_Prepare_LimmaVoom.include_heatmap

padj_significance_cutoff = params.DE_module_Prepare_LimmaVoom.padj_significance_cutoff
fc_significance_cutoff = params.DE_module_Prepare_LimmaVoom.fc_significance_cutoff
padj_floor = params.DE_module_Prepare_LimmaVoom.padj_floor
fc_ceiling = params.DE_module_Prepare_LimmaVoom.fc_ceiling

convert_names = params.DE_module_Prepare_LimmaVoom.convert_names
count_file_names = params.DE_module_Prepare_LimmaVoom.count_file_names
converted_name = params.DE_module_Prepare_LimmaVoom.converted_name
num_labeled = params.DE_module_Prepare_LimmaVoom.num_labeled
highlighted_genes = params.DE_module_Prepare_LimmaVoom.highlighted_genes
include_volcano_highlighted = params.DE_module_Prepare_LimmaVoom.include_volcano_highlighted
include_ma_highlighted = params.DE_module_Prepare_LimmaVoom.include_ma_highlighted

//* @style @condition:{convert_names="true", count_file_names, converted_name},{convert_names="false"},{include_batch_correction="true", batch_correction_column, batch_correction_group_column, batch_normalization_algorithm,use_batch_corrected_in_DE},{include_batch_correction="false"},{include_limma="true", normalization_method, logratioTrim, sumTrim, doWeighting, Acutoff, include_volcano, include_ma, include_heatmap, padj_significance_cutoff, fc_significance_cutoff, padj_floor, fc_ceiling, convert_names, count_file_names, converted_name, num_labeled, highlighted_genes},{include_limma="false"},{normalization_method="TMM", logratioTrim, sumTrim, doWeighting, Acutoff},{normalization_method="TMMwsp", logratioTrim, sumTrim, doWeighting, Acutoff},{normalization_method="RLE"},{normalization_method="upperquartile", p},{normalization_method="none"},{include_pca="true", transformation, pca_color, pca_shape, pca_fill, pca_transparency, pca_label},{include_pca="false"} @multicolumn:{include_distribution, include_all2all, include_pca},{filter_type, min_count, min_samples,min_counts_per_sample},{include_batch_correction, batch_correction_column, batch_correction_group_column, batch_normalization_algorithm},{pca_color, pca_shape, pca_fill, pca_transparency, pca_label},{include_limma, use_batch_corrected_in_DE},{normalization_method,logratioTrim,sumTrim,doWeighting,Acutoff,p},{padj_significance_cutoff, fc_significance_cutoff, padj_floor, fc_ceiling},{convert_names, count_file_names, converted_name},{include_volcano, include_ma, include_heatmap}{include_volcano_highlighted,include_ma_highlighted} 

include_distribution = include_distribution == 'true' ? 'TRUE' : 'FALSE'
include_all2all = include_all2all == 'true' ? 'TRUE' : 'FALSE'
include_pca = include_pca == 'true' ? 'TRUE' : 'FALSE'
include_batch_correction = include_batch_correction == 'true' ? 'TRUE' : 'FALSE'
include_limma = include_limma == 'true' ? 'TRUE' : 'FALSE'
use_batch_corrected_in_DE = use_batch_corrected_in_DE  == 'true' ? 'TRUE' : 'FALSE'
convert_names = convert_names == 'true' ? 'TRUE' : 'FALSE'
include_ma = include_ma == 'true' ? 'TRUE' : 'FALSE'
include_volcano = include_volcano == 'true' ? 'TRUE' : 'FALSE'
include_heatmap = include_heatmap == 'true' ? 'TRUE' : 'FALSE'

doWeighting = doWeighting == 'true' ? 'TRUE' : 'FALSE'
TMM_args = normalization_method.equals('TMM') || normalization_method.equals('TMMwsp') ? '--logratio-trim ' + logratioTrim + ' --sum-trim ' + sumTrim + ' --do-weighting ' + doWeighting + ' --A-cutoff="' + Acutoff + '"' : ''
upperquartile_args = normalization_method.equals('upperquartile') ? '--p ' + p : ''

excluded_events = excluded_events.replace("\n", " ").replace(',', ' ')

pca_color_arg = pca_color.equals('') ? '' : '--pca-color ' + pca_color
pca_shape_arg = pca_shape.equals('') ? '' : '--pca-shape ' + pca_shape
pca_fill_arg = pca_fill.equals('') ? '' : '--pca-fill ' + pca_fill
pca_transparency_arg = pca_transparency.equals('') ? '' : '--pca-transparency ' + pca_transparency
pca_label_arg = pca_label.equals('') ? '' : '--pca-label ' + pca_label

highlighted_genes = highlighted_genes.replace("\n", " ").replace(',', ' ')

excluded_events_arg = excluded_events.equals('') ? '' : '--excluded-events ' + excluded_events
highlighted_genes_arg = highlighted_genes.equals('') ? '' : '--highlighted-genes ' + highlighted_genes
include_ma_highlighted = include_ma_highlighted == 'true' ? 'TRUE' : 'FALSE'
include_volcano_highlighted = include_volcano_highlighted == 'true' ? 'TRUE' : 'FALSE'

threads = task.cpus

"""
mkdir inputs
mkdir outputs
cp ${groups_file} inputs/${groups_file}
cp ${compare_file} inputs/${compare_file}
cp ${countsFile} inputs/${countsFile}
cp inputs/${groups_file} inputs/.de_metadata.txt
cp inputs/${compare_file} inputs/.comparisons.tsv

prepare_limmaVoom.py \
--counts inputs/${countsFile} --groups inputs/${groups_file} --comparisons inputs/${compare_file} --feature-type ${feature_type} \
--include-distribution ${include_distribution} --include-all2all ${include_all2all} --include-pca ${include_pca} \
--filter-type ${filter_type} --min-counts-per-event ${min_count} --min-samples-per-event ${min_samples} --min-counts-per-sample ${min_counts_per_sample} \
--transformation ${transformation} ${pca_color_arg} ${pca_shape_arg} ${pca_fill_arg} ${pca_transparency_arg} ${pca_label_arg} \
--include-batch-correction ${include_batch_correction} --batch-correction-column ${batch_correction_column} --batch-correction-group-column ${batch_correction_group_column} --batch-normalization-algorithm ${batch_normalization_algorithm} \
--include-limma ${include_limma} \
--use-batch-correction-in-DE ${use_batch_corrected_in_DE} --normalization-method ${normalization_method} ${TMM_args} ${upperquartile_args} \
--include-volcano ${include_volcano} --include-ma ${include_ma} --include-heatmap ${include_heatmap} \
--padj-significance-cutoff ${padj_significance_cutoff} --fc-significance-cutoff ${fc_significance_cutoff} --padj-floor ${padj_floor} --fc-ceiling ${fc_ceiling} \
--convert-names ${convert_names} --count-file-names ${count_file_names} --converted-names ${converted_name} --num-labeled ${num_labeled} \
${highlighted_genes_arg} --include-volcano-highlighted ${include_volcano_highlighted} --include-ma-highlighted ${include_ma_highlighted} \
${excluded_events_arg} \
--threads ${threads}

mkdir DE_reports
mv *.Rmd DE_reports
mv *.html DE_reports
mv inputs DE_reports/
mv outputs DE_reports/
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 5
    $MEMORY = 30 
}
//* platform
//* platform
//* autofill

process DE_module_Prepare_GSEA_DESeq2 {

input:
 val postfix
 path input
 val run_GSEA

output:
 path "GSEA_reports"  ,emit:g2_33_outputFile01_g2_37 
 path "GSEA"  ,emit:g2_33_outputFile11 

container 'quay.io/viascientific/gsea_module:1.0.0'

// SET second output to "{GSEA,outputs}" when launched apps can reach parent directory

when:
run_GSEA == 'yes'

script:

if (postfix.equals(" ")) {
	postfix = ''
}

event_column = params.DE_module_Prepare_GSEA_DESeq2.event_column
fold_change_column = params.DE_module_Prepare_GSEA_DESeq2.fold_change_column

if (params.genome_build.startsWith("human_")) {
	species = 'human'
} else if (params.genome_build.startsWith("mouse_")) {
	species = 'mouse'
} else {
	species = 'NA'
}

local_species = params.DE_module_Prepare_GSEA_DESeq2.local_species
H = params.DE_module_Prepare_GSEA_DESeq2.H
C1 = params.DE_module_Prepare_GSEA_DESeq2.C1
C2 = params.DE_module_Prepare_GSEA_DESeq2.C2
C2_CGP = params.DE_module_Prepare_GSEA_DESeq2.C2_CGP
C2_CP = params.DE_module_Prepare_GSEA_DESeq2.C2_CP
C3_MIR = params.DE_module_Prepare_GSEA_DESeq2.C3_MIR
C3_TFT = params.DE_module_Prepare_GSEA_DESeq2.C3_TFT
C4 = params.DE_module_Prepare_GSEA_DESeq2.C4
C4_CGN = params.DE_module_Prepare_GSEA_DESeq2.C4_CGN
C4_CM = params.DE_module_Prepare_GSEA_DESeq2.C4_CM
C5 = params.DE_module_Prepare_GSEA_DESeq2.C5
C5_GO = params.DE_module_Prepare_GSEA_DESeq2.C5_GO
C5_GO_BP = params.DE_module_Prepare_GSEA_DESeq2.C5_GO_BP
C5_GO_CC = params.DE_module_Prepare_GSEA_DESeq2.C5_GO_CC
C5_GO_MF = params.DE_module_Prepare_GSEA_DESeq2.C5_GO_MF
C5_HPO = params.DE_module_Prepare_GSEA_DESeq2.C5_HPO
C6 = params.DE_module_Prepare_GSEA_DESeq2.C6
C7 = params.DE_module_Prepare_GSEA_DESeq2.C7
C8 = params.DE_module_Prepare_GSEA_DESeq2.C8
MH = params.DE_module_Prepare_GSEA_DESeq2.MH
M1 = params.DE_module_Prepare_GSEA_DESeq2.M1
M2 = params.DE_module_Prepare_GSEA_DESeq2.M2
M2_CGP = params.DE_module_Prepare_GSEA_DESeq2.M2_CGP
M2_CP = params.DE_module_Prepare_GSEA_DESeq2.M2_CP
M3_GTRD = params.DE_module_Prepare_GSEA_DESeq2.M3_GTRD
M3_miRDB = params.DE_module_Prepare_GSEA_DESeq2.M3_miRDB
M5 = params.DE_module_Prepare_GSEA_DESeq2.M5
M5_GO = params.DE_module_Prepare_GSEA_DESeq2.M5_GO
M5_GO_BP = params.DE_module_Prepare_GSEA_DESeq2.M5_GO_BP
M5_GO_CC = params.DE_module_Prepare_GSEA_DESeq2.M5_GO_CC
M5_GO_MF = params.DE_module_Prepare_GSEA_DESeq2.M5_GO_MF
M5_MPT = params.DE_module_Prepare_GSEA_DESeq2.M5_MPT
M8 = params.DE_module_Prepare_GSEA_DESeq2.M8

minSize = params.DE_module_Prepare_GSEA_DESeq2.minSize
maxSize = params.DE_module_Prepare_GSEA_DESeq2.maxSize

nes_significance_cutoff = params.DE_module_Prepare_GSEA_DESeq2.nes_significance_cutoff
padj_significance_cutoff = params.DE_module_Prepare_GSEA_DESeq2.padj_significance_cutoff

seed = params.DE_module_Prepare_GSEA_DESeq2.seed

//* @style @condition:{local_species="human",H,C1,C2,C2_CGP,C2_CP,C3_MIR,C3_TFT,C4,C4_CGN,C4_CM,C5,C5_GO,C5_GO_BP,C5_GO_CC,C5_GO_MF,C5_HPO,C6,C7,C8},{local_species="mouse",MH,M1,M2,M2_CGP,M2_CP,M3_GTRD,M3_miRDB,M5,M5_GO,M5_GO_BP,M5_GO_CC,M5_GO_MF,M5_MPT,M8} @multicolumn:{event_column, fold_change_column}, {gmt_list, minSize, maxSize},{H,C1,C2,C2_CGP}, {C2_CP,C3_MIR,C3_TFT,C4},{C4_CGN,C4_CM, C5,C5_GO},{C5_GO_BP,C5_GO_CC,C5_GO_MF,C5_HPO},{C6,C7,C8},{MH,M1,M2,M2_CGP},{M2_CP,M3_GTRD,M3_miRDB,M5},{M5_GO,M5_GO_BP,M5_GO_CC,M5_GO_MF},{M5_MPT,M8},{nes_significance_cutoff, padj_significance_cutoff}

H        = H        == 'true' && species == 'human' ? ' h.all.v2023.1.Hs.entrez.gmt'    : ''
C1       = C1       == 'true' && species == 'human' ? ' c1.all.v2023.1.Hs.entrez.gmt'   : ''
C2       = C2       == 'true' && species == 'human' ? ' c2.all.v2023.1.Hs.entrez.gmt'   : ''
C2_CGP   = C2_CGP   == 'true' && species == 'human' ? ' c2.cgp.v2023.1.Hs.entrez.gmt'   : ''
C2_CP    = C2_CP    == 'true' && species == 'human' ? ' c2.cp.v2023.1.Hs.entrez.gmt'    : ''
C3_MIR   = C3_MIR   == 'true' && species == 'human' ? ' c3.mir.v2023.1.Hs.entrez.gmt'   : ''
C3_TFT   = C3_TFT   == 'true' && species == 'human' ? ' c3.tft.v2023.1.Hs.entrez.gmt'   : ''
C4       = C4       == 'true' && species == 'human' ? ' c4.all.v2023.1.Hs.entrez.gmt'   : ''
C4_CGN   = C4_CGN   == 'true' && species == 'human' ? ' c4.cgn.v2023.1.Hs.entrez.gmt'   : ''
C4_CM    = C4_CM    == 'true' && species == 'human' ? ' c4.cm.v2023.1.Hs.entrez.gmt'    : ''
C5       = C5       == 'true' && species == 'human' ? ' c5.all.v2023.1.Hs.entrez.gmt'   : ''
C5_GO    = C5_GO    == 'true' && species == 'human' ? ' c5.go.v2023.1.Hs.entrez.gmt'    : ''
C5_GO_BP = C5_GO_BP == 'true' && species == 'human' ? ' c5.go.bp.v2023.1.Hs.entrez.gmt' : ''
C5_GO_CC = C5_GO_CC == 'true' && species == 'human' ? ' c5.go.cc.v2023.1.Hs.entrez.gmt' : ''
C5_GO_MF = C5_GO_MF == 'true' && species == 'human' ? ' c5.go.mf.v2023.1.Hs.entrez.gmt' : ''
C5_HPO   = C5_HPO   == 'true' && species == 'human' ? ' c5.hpo.v2023.1.Hs.entrez.gmt'   : ''
C6       = C6       == 'true' && species == 'human' ? ' c6.all.v2023.1.Hs.entrez.gmt'   : ''
C7       = C7       == 'true' && species == 'human' ? ' c7.all.v2023.1.Hs.entrez.gmt'   : ''
C8       = C8       == 'true' && species == 'human' ? ' c8.all.v2023.1.Hs.entrez.gmt'   : ''
MH       = MH       == 'true' && species == 'mouse' ? ' mh.all.v2023.1.Mm.entrez.gmt'   : ''    
M1       = M1       == 'true' && species == 'mouse' ? ' m1.all.v2023.1.Mm.entrez.gmt'   : ''    
M2       = M2       == 'true' && species == 'mouse' ? ' m2.all.v2023.1.Mm.entrez.gmt'   : ''    
M2_CGP   = M2_CGP   == 'true' && species == 'mouse' ? ' m2.cgp.v2023.1.Mm.entrez.gmt'   : ''
M2_CP    = M2_CP    == 'true' && species == 'mouse' ? ' m2.cp.v2023.1.Mm.entrez.gmt'    : '' 
M3_GTRD  = M3_GTRD  == 'true' && species == 'mouse' ? ' m3.gtrd.v2023.1.Mm.entrez.gmt'  : ''
M3_miRDB = M3_miRDB == 'true' && species == 'mouse' ? ' m3.mirdb.v2023.1.Mm.entrez.gmt' : ''
M5       = M5       == 'true' && species == 'mouse' ? ' m5.all.v2023.1.Mm.entrez.gmt'   : ''    
M5_GO    = M5_GO    == 'true' && species == 'mouse' ? ' m5.go.v2023.1.Mm.entrez.gmt'    : '' 
M5_GO_BP = M5_GO_BP == 'true' && species == 'mouse' ? ' m5.go.bp.v2023.1.Mm.entrez.gmt' : ''
M5_GO_CC = M5_GO_CC == 'true' && species == 'mouse' ? ' m5.go.cc.v2023.1.Mm.entrez.gmt' : ''
M5_GO_MF = M5_GO_MF == 'true' && species == 'mouse' ? ' m5.go.mf.v2023.1.Mm.entrez.gmt' : ''
M5_MPT   = M5_MPT   == 'true' && species == 'mouse' ? ' m5.mpt.v2023.1.Mm.entrez.gmt'   : ''
M8       = M8       == 'true' && species == 'mouse' ? ' m8.all.v2023.1.Mm.entrez.gmt'   : ''

gmt_list = H + C1 + C2 + C2_CGP + C2_CP + C3_MIR + C3_TFT + C4 + C4_CGN + C4_CM + C5 + C5_GO + C5_GO_BP + C5_GO_CC + C5_GO_MF + C5_HPO + C6 + C7 + C8 + MH + M1 + M2 + M2_CGP + M2_CP + M3_GTRD + M3_miRDB + M5 + M5_GO + M5_GO_BP + M5_GO_CC + M5_GO_MF + M5_MPT + M8

if (gmt_list.equals("")){
	gmt_list = 'h.all.v2023.1.Hs.entrez.gmt'
}

"""
prepare_GSEA.py \
--input ${input} --species ${species} --event-column ${event_column} --fold-change-column ${fold_change_column} \
--GMT-key /data/gmt_key.txt --GMT-source /data --GMT-list ${gmt_list} --minSize ${minSize} --maxSize ${maxSize} \
--NES ${nes_significance_cutoff} --pvalue ${padj_significance_cutoff} \
--seed ${seed} --threads ${task.cpus} --postfix '_gsea${postfix}'

cp -R outputs GSEA/

mkdir GSEA_reports
cp -R GSEA GSEA_reports/
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 4 
}
//* platform
//* platform
//* autofill

process DE_module_DESeq2_Analysis {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /(.*.Rmd|.*.html|inputs|outputs|GSEA)$/) "DESeq2/$filename"}
input:
 path DE_reports
 path GSEA_reports

output:
 path "{*.Rmd,*.html,inputs,outputs,GSEA}"  ,emit:g2_37_outputDir00 

container 'quay.io/viascientific/de_module:2.1.0'

script:

"""
mv DE_reports/* .

if [ -d "GSEA_reports" ]; then
    mv GSEA_reports/* .
fi
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 5
    $MEMORY = 30 
}
//* platform
//* platform
//* autofill

process DE_module_Prepare_GSEA_LimmaVoom {

input:
 val postfix
 path input
 val run_GSEA

output:
 path "GSEA_reports"  ,emit:g2_41_outputFile01_g2_39 
 path "GSEA"  ,emit:g2_41_outputFile11 

container 'quay.io/viascientific/gsea_module:1.0.0'

// SET second output to "{GSEA,outputs}" when launched apps can reach parent directory

when:
run_GSEA == 'yes'

script:

if (postfix.equals(" ")) {
	postfix = ''
}

event_column = params.DE_module_Prepare_GSEA_LimmaVoom.event_column
fold_change_column = params.DE_module_Prepare_GSEA_LimmaVoom.fold_change_column

if (params.genome_build.startsWith("human_")) {
	species = 'human'
} else if (params.genome_build.startsWith("mouse_")) {
	species = 'mouse'
} else {
	species = 'NA'
}

local_species = params.DE_module_Prepare_GSEA_LimmaVoom.local_species
H = params.DE_module_Prepare_GSEA_LimmaVoom.H
C1 = params.DE_module_Prepare_GSEA_LimmaVoom.C1
C2 = params.DE_module_Prepare_GSEA_LimmaVoom.C2
C2_CGP = params.DE_module_Prepare_GSEA_LimmaVoom.C2_CGP
C2_CP = params.DE_module_Prepare_GSEA_LimmaVoom.C2_CP
C3_MIR = params.DE_module_Prepare_GSEA_LimmaVoom.C3_MIR
C3_TFT = params.DE_module_Prepare_GSEA_LimmaVoom.C3_TFT
C4 = params.DE_module_Prepare_GSEA_LimmaVoom.C4
C4_CGN = params.DE_module_Prepare_GSEA_LimmaVoom.C4_CGN
C4_CM = params.DE_module_Prepare_GSEA_LimmaVoom.C4_CM
C5 = params.DE_module_Prepare_GSEA_LimmaVoom.C5
C5_GO = params.DE_module_Prepare_GSEA_LimmaVoom.C5_GO
C5_GO_BP = params.DE_module_Prepare_GSEA_LimmaVoom.C5_GO_BP
C5_GO_CC = params.DE_module_Prepare_GSEA_LimmaVoom.C5_GO_CC
C5_GO_MF = params.DE_module_Prepare_GSEA_LimmaVoom.C5_GO_MF
C5_HPO = params.DE_module_Prepare_GSEA_LimmaVoom.C5_HPO
C6 = params.DE_module_Prepare_GSEA_LimmaVoom.C6
C7 = params.DE_module_Prepare_GSEA_LimmaVoom.C7
C8 = params.DE_module_Prepare_GSEA_LimmaVoom.C8
MH = params.DE_module_Prepare_GSEA_LimmaVoom.MH
M1 = params.DE_module_Prepare_GSEA_LimmaVoom.M1
M2 = params.DE_module_Prepare_GSEA_LimmaVoom.M2
M2_CGP = params.DE_module_Prepare_GSEA_LimmaVoom.M2_CGP
M2_CP = params.DE_module_Prepare_GSEA_LimmaVoom.M2_CP
M3_GTRD = params.DE_module_Prepare_GSEA_LimmaVoom.M3_GTRD
M3_miRDB = params.DE_module_Prepare_GSEA_LimmaVoom.M3_miRDB
M5 = params.DE_module_Prepare_GSEA_LimmaVoom.M5
M5_GO = params.DE_module_Prepare_GSEA_LimmaVoom.M5_GO
M5_GO_BP = params.DE_module_Prepare_GSEA_LimmaVoom.M5_GO_BP
M5_GO_CC = params.DE_module_Prepare_GSEA_LimmaVoom.M5_GO_CC
M5_GO_MF = params.DE_module_Prepare_GSEA_LimmaVoom.M5_GO_MF
M5_MPT = params.DE_module_Prepare_GSEA_LimmaVoom.M5_MPT
M8 = params.DE_module_Prepare_GSEA_LimmaVoom.M8

minSize = params.DE_module_Prepare_GSEA_LimmaVoom.minSize
maxSize = params.DE_module_Prepare_GSEA_LimmaVoom.maxSize

nes_significance_cutoff = params.DE_module_Prepare_GSEA_LimmaVoom.nes_significance_cutoff
padj_significance_cutoff = params.DE_module_Prepare_GSEA_LimmaVoom.padj_significance_cutoff

seed = params.DE_module_Prepare_GSEA_LimmaVoom.seed

//* @style @condition:{local_species="human",H,C1,C2,C2_CGP,C2_CP,C3_MIR,C3_TFT,C4,C4_CGN,C4_CM,C5,C5_GO,C5_GO_BP,C5_GO_CC,C5_GO_MF,C5_HPO,C6,C7,C8},{local_species="mouse",MH,M1,M2,M2_CGP,M2_CP,M3_GTRD,M3_miRDB,M5,M5_GO,M5_GO_BP,M5_GO_CC,M5_GO_MF,M5_MPT,M8} @multicolumn:{event_column, fold_change_column}, {gmt_list, minSize, maxSize},{H,C1,C2,C2_CGP}, {C2_CP,C3_MIR,C3_TFT,C4},{C4_CGN,C4_CM, C5,C5_GO},{C5_GO_BP,C5_GO_CC,C5_GO_MF,C5_HPO},{C6,C7,C8},{MH,M1,M2,M2_CGP},{M2_CP,M3_GTRD,M3_miRDB,M5},{M5_GO,M5_GO_BP,M5_GO_CC,M5_GO_MF},{M5_MPT,M8},{nes_significance_cutoff, padj_significance_cutoff}

H        = H        == 'true' && species == 'human' ? ' h.all.v2023.1.Hs.entrez.gmt'    : ''
C1       = C1       == 'true' && species == 'human' ? ' c1.all.v2023.1.Hs.entrez.gmt'   : ''
C2       = C2       == 'true' && species == 'human' ? ' c2.all.v2023.1.Hs.entrez.gmt'   : ''
C2_CGP   = C2_CGP   == 'true' && species == 'human' ? ' c2.cgp.v2023.1.Hs.entrez.gmt'   : ''
C2_CP    = C2_CP    == 'true' && species == 'human' ? ' c2.cp.v2023.1.Hs.entrez.gmt'    : ''
C3_MIR   = C3_MIR   == 'true' && species == 'human' ? ' c3.mir.v2023.1.Hs.entrez.gmt'   : ''
C3_TFT   = C3_TFT   == 'true' && species == 'human' ? ' c3.tft.v2023.1.Hs.entrez.gmt'   : ''
C4       = C4       == 'true' && species == 'human' ? ' c4.all.v2023.1.Hs.entrez.gmt'   : ''
C4_CGN   = C4_CGN   == 'true' && species == 'human' ? ' c4.cgn.v2023.1.Hs.entrez.gmt'   : ''
C4_CM    = C4_CM    == 'true' && species == 'human' ? ' c4.cm.v2023.1.Hs.entrez.gmt'    : ''
C5       = C5       == 'true' && species == 'human' ? ' c5.all.v2023.1.Hs.entrez.gmt'   : ''
C5_GO    = C5_GO    == 'true' && species == 'human' ? ' c5.go.v2023.1.Hs.entrez.gmt'    : ''
C5_GO_BP = C5_GO_BP == 'true' && species == 'human' ? ' c5.go.bp.v2023.1.Hs.entrez.gmt' : ''
C5_GO_CC = C5_GO_CC == 'true' && species == 'human' ? ' c5.go.cc.v2023.1.Hs.entrez.gmt' : ''
C5_GO_MF = C5_GO_MF == 'true' && species == 'human' ? ' c5.go.mf.v2023.1.Hs.entrez.gmt' : ''
C5_HPO   = C5_HPO   == 'true' && species == 'human' ? ' c5.hpo.v2023.1.Hs.entrez.gmt'   : ''
C6       = C6       == 'true' && species == 'human' ? ' c6.all.v2023.1.Hs.entrez.gmt'   : ''
C7       = C7       == 'true' && species == 'human' ? ' c7.all.v2023.1.Hs.entrez.gmt'   : ''
C8       = C8       == 'true' && species == 'human' ? ' c8.all.v2023.1.Hs.entrez.gmt'   : ''
MH       = MH       == 'true' && species == 'mouse' ? ' mh.all.v2023.1.Mm.entrez.gmt'   : ''    
M1       = M1       == 'true' && species == 'mouse' ? ' m1.all.v2023.1.Mm.entrez.gmt'   : ''    
M2       = M2       == 'true' && species == 'mouse' ? ' m2.all.v2023.1.Mm.entrez.gmt'   : ''    
M2_CGP   = M2_CGP   == 'true' && species == 'mouse' ? ' m2.cgp.v2023.1.Mm.entrez.gmt'   : ''
M2_CP    = M2_CP    == 'true' && species == 'mouse' ? ' m2.cp.v2023.1.Mm.entrez.gmt'    : '' 
M3_GTRD  = M3_GTRD  == 'true' && species == 'mouse' ? ' m3.gtrd.v2023.1.Mm.entrez.gmt'  : ''
M3_miRDB = M3_miRDB == 'true' && species == 'mouse' ? ' m3.mirdb.v2023.1.Mm.entrez.gmt' : ''
M5       = M5       == 'true' && species == 'mouse' ? ' m5.all.v2023.1.Mm.entrez.gmt'   : ''    
M5_GO    = M5_GO    == 'true' && species == 'mouse' ? ' m5.go.v2023.1.Mm.entrez.gmt'    : '' 
M5_GO_BP = M5_GO_BP == 'true' && species == 'mouse' ? ' m5.go.bp.v2023.1.Mm.entrez.gmt' : ''
M5_GO_CC = M5_GO_CC == 'true' && species == 'mouse' ? ' m5.go.cc.v2023.1.Mm.entrez.gmt' : ''
M5_GO_MF = M5_GO_MF == 'true' && species == 'mouse' ? ' m5.go.mf.v2023.1.Mm.entrez.gmt' : ''
M5_MPT   = M5_MPT   == 'true' && species == 'mouse' ? ' m5.mpt.v2023.1.Mm.entrez.gmt'   : ''
M8       = M8       == 'true' && species == 'mouse' ? ' m8.all.v2023.1.Mm.entrez.gmt'   : ''

gmt_list = H + C1 + C2 + C2_CGP + C2_CP + C3_MIR + C3_TFT + C4 + C4_CGN + C4_CM + C5 + C5_GO + C5_GO_BP + C5_GO_CC + C5_GO_MF + C5_HPO + C6 + C7 + C8 + MH + M1 + M2 + M2_CGP + M2_CP + M3_GTRD + M3_miRDB + M5 + M5_GO + M5_GO_BP + M5_GO_CC + M5_GO_MF + M5_MPT + M8

if (gmt_list.equals("")){
	gmt_list = 'h.all.v2023.1.Hs.entrez.gmt'
}

"""
prepare_GSEA.py \
--input ${input} --species ${species} --event-column ${event_column} --fold-change-column ${fold_change_column} \
--GMT-key /data/gmt_key.txt --GMT-source /data --GMT-list ${gmt_list} --minSize ${minSize} --maxSize ${maxSize} \
--NES ${nes_significance_cutoff} --pvalue ${padj_significance_cutoff} \
--seed ${seed} --threads ${task.cpus} --postfix '_gsea${postfix}'

cp -R outputs GSEA/

mkdir GSEA_reports
cp -R GSEA GSEA_reports/
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 4 
}
//* platform
//* platform
//* autofill

process DE_module_LimmaVoom_Analysis {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /(.*.Rmd|.*.html|inputs|outputs|GSEA)$/) "limmaVoom/$filename"}
input:
 path DE_reports
 path GSEA_reports

output:
 path "{*.Rmd,*.html,inputs,outputs,GSEA}"  ,emit:g2_39_outputDir00 

container 'quay.io/viascientific/de_module:2.1.0'

script:

"""
mv DE_reports/* .

if [ -d "GSEA_reports" ]; then
    mv GSEA_reports/* .
fi
"""
}


workflow {


detect_library_type(g_8_0_g_24,g_6_1_g_24)
g_24_bamFile03_g1_9 = detect_library_type.out.g_24_bamFile03_g1_9
(g_24_bamFile00_g1_1) = [g_24_bamFile03_g1_9]
g_24_mate10_g1_9 = detect_library_type.out.g_24_mate10_g1_9
(g_24_mate11_g1_1) = [g_24_mate10_g1_9]


Check_and_Build_Module_Check_Genome_GTF()
g0_21_genome00_g0_58 = Check_and_Build_Module_Check_Genome_GTF.out.g0_21_genome00_g0_58
g0_21_gtfFile10_g0_57 = Check_and_Build_Module_Check_Genome_GTF.out.g0_21_gtfFile10_g0_57


if (!(params.replace_geneID_with_geneName == "yes")){
g0_21_gtfFile10_g0_57.set{g0_57_gtfFile01_g0_58}
} else {

Check_and_Build_Module_convert_gtf_attributes(g0_21_gtfFile10_g0_57)
g0_57_gtfFile01_g0_58 = Check_and_Build_Module_convert_gtf_attributes.out.g0_57_gtfFile01_g0_58
}



if (!(params.add_sequences_to_reference == "yes")){
g0_21_genome00_g0_58.set{g0_58_genome00_g0_52}
(g0_58_genome01_g0_54) = [g0_58_genome00_g0_52]
g0_57_gtfFile01_g0_58.set{g0_58_gtfFile10_g0_53}
(g0_58_gtfFile10_g0_54) = [g0_58_gtfFile10_g0_53]
} else {

Check_and_Build_Module_Add_custom_seq_to_genome_gtf(g0_21_genome00_g0_58,g0_57_gtfFile01_g0_58,g_3_2_g0_58,g_4_3_g0_58)
g0_58_genome00_g0_52 = Check_and_Build_Module_Add_custom_seq_to_genome_gtf.out.g0_58_genome00_g0_52
(g0_58_genome01_g0_54) = [g0_58_genome00_g0_52]
g0_58_gtfFile10_g0_53 = Check_and_Build_Module_Add_custom_seq_to_genome_gtf.out.g0_58_gtfFile10_g0_53
(g0_58_gtfFile10_g0_54) = [g0_58_gtfFile10_g0_53]
}


Check_and_Build_Module_Check_BED12(g0_58_gtfFile10_g0_53)
g0_53_bed03_g0_54 = Check_and_Build_Module_Check_BED12.out.g0_53_bed03_g0_54


Check_and_Build_Module_Check_chrom_sizes_and_index(g0_58_genome00_g0_52)
g0_52_genomeSizes02_g0_54 = Check_and_Build_Module_Check_chrom_sizes_and_index.out.g0_52_genomeSizes02_g0_54

g0_58_gtfFile10_g0_54= g0_58_gtfFile10_g0_54.ifEmpty(ch_empty_file_1) 
g0_58_genome01_g0_54= g0_58_genome01_g0_54.ifEmpty(ch_empty_file_2) 
g0_52_genomeSizes02_g0_54= g0_52_genomeSizes02_g0_54.ifEmpty(ch_empty_file_3) 
g0_53_bed03_g0_54= g0_53_bed03_g0_54.ifEmpty(ch_empty_file_4) 


Check_and_Build_Module_check_files(g0_58_gtfFile10_g0_54,g0_58_genome01_g0_54,g0_52_genomeSizes02_g0_54,g0_53_bed03_g0_54)
g0_54_gtfFile01_g1_9 = Check_and_Build_Module_check_files.out.g0_54_gtfFile01_g1_9
(g0_54_gtfFile01_g1_14,g0_54_gtfFile01_g1_15,g0_54_gtfFile03_g1_1) = [g0_54_gtfFile01_g1_9,g0_54_gtfFile01_g1_9,g0_54_gtfFile01_g1_9]
g0_54_genome12_g1_9 = Check_and_Build_Module_check_files.out.g0_54_genome12_g1_9
g0_54_genomeSizes22 = Check_and_Build_Module_check_files.out.g0_54_genomeSizes22
g0_54_bed33 = Check_and_Build_Module_check_files.out.g0_54_bed33


Bam_Quantify_Module_featureCounts_Prep(g_5_0_g1_0)
g1_0_run_parameters02_g1_1 = Bam_Quantify_Module_featureCounts_Prep.out.g1_0_run_parameters02_g1_1


Bam_Quantify_Module_featureCounts(g_24_bamFile00_g1_1,g_24_mate11_g1_1,g1_0_run_parameters02_g1_1,g0_54_gtfFile03_g1_1)
g1_1_outputFileTSV00_g1_2 = Bam_Quantify_Module_featureCounts.out.g1_1_outputFileTSV00_g1_2


Bam_Quantify_Module_featureCounts_summary(g1_1_outputFileTSV00_g1_2.collect())
g1_2_outputFile00_g2_25 = Bam_Quantify_Module_featureCounts_summary.out.g1_2_outputFile00_g2_25
(g1_2_outputFile00_g2_24) = [g1_2_outputFile00_g2_25]
g1_2_outFileTSV11 = Bam_Quantify_Module_featureCounts_summary.out.g1_2_outFileTSV11


Bam_Quantify_Module_salmon_bam_quant(g_24_mate10_g1_9,g0_54_gtfFile01_g1_9,g0_54_genome12_g1_9,g_24_bamFile03_g1_9,g_23_4_g1_9)
g1_9_outputDir00_g1_14 = Bam_Quantify_Module_salmon_bam_quant.out.g1_9_outputDir00_g1_14


Bam_Quantify_Module_Salmon_transcript_to_gene_count(g1_9_outputDir00_g1_14,g0_54_gtfFile01_g1_14)
g1_14_outputDir00_g1_15 = Bam_Quantify_Module_Salmon_transcript_to_gene_count.out.g1_14_outputDir00_g1_15


Bam_Quantify_Module_Salmon_Summary(g1_14_outputDir00_g1_15.collect(),g0_54_gtfFile01_g1_15)
g1_15_outputFile00 = Bam_Quantify_Module_Salmon_Summary.out.g1_15_outputFile00



DE_module_Prepare_DESeq2(g1_2_outputFile00_g2_24,g_14_1_g2_24,g_13_2_g2_24,g_10_3_g2_24)
g2_24_outputFile00_g2_37 = DE_module_Prepare_DESeq2.out.g2_24_outputFile00_g2_37
g2_24_postfix10_g2_33 = DE_module_Prepare_DESeq2.out.g2_24_postfix10_g2_33
g2_24_outputFile21_g2_33 = DE_module_Prepare_DESeq2.out.g2_24_outputFile21_g2_33



DE_module_Prepare_LimmaVoom(g1_2_outputFile00_g2_25,g_14_1_g2_25,g_13_2_g2_25,g_11_3_g2_25)
g2_25_outputFile00_g2_39 = DE_module_Prepare_LimmaVoom.out.g2_25_outputFile00_g2_39
g2_25_postfix10_g2_41 = DE_module_Prepare_LimmaVoom.out.g2_25_postfix10_g2_41
g2_25_outputFile21_g2_41 = DE_module_Prepare_LimmaVoom.out.g2_25_outputFile21_g2_41

g2_24_postfix10_g2_33= g2_24_postfix10_g2_33.ifEmpty("") 


DE_module_Prepare_GSEA_DESeq2(g2_24_postfix10_g2_33,g2_24_outputFile21_g2_33,g_9_2_g2_33)
g2_33_outputFile01_g2_37 = DE_module_Prepare_GSEA_DESeq2.out.g2_33_outputFile01_g2_37
g2_33_outputFile11 = DE_module_Prepare_GSEA_DESeq2.out.g2_33_outputFile11

g2_33_outputFile01_g2_37= g2_33_outputFile01_g2_37.ifEmpty(ch_empty_file_1) 


DE_module_DESeq2_Analysis(g2_24_outputFile00_g2_37,g2_33_outputFile01_g2_37)
g2_37_outputDir00 = DE_module_DESeq2_Analysis.out.g2_37_outputDir00

g2_25_postfix10_g2_41= g2_25_postfix10_g2_41.ifEmpty("") 


DE_module_Prepare_GSEA_LimmaVoom(g2_25_postfix10_g2_41,g2_25_outputFile21_g2_41,g_12_2_g2_41)
g2_41_outputFile01_g2_39 = DE_module_Prepare_GSEA_LimmaVoom.out.g2_41_outputFile01_g2_39
g2_41_outputFile11 = DE_module_Prepare_GSEA_LimmaVoom.out.g2_41_outputFile11

g2_41_outputFile01_g2_39= g2_41_outputFile01_g2_39.ifEmpty(ch_empty_file_1) 


DE_module_LimmaVoom_Analysis(g2_25_outputFile00_g2_39,g2_41_outputFile01_g2_39)
g2_39_outputDir00 = DE_module_LimmaVoom_Analysis.out.g2_39_outputDir00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
