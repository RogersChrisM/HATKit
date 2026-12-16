#!/usr/bin/env python3
# Revised 2026-10-30: added --onlyOneLabel
## v3: Generates volcano plot, MA plot, replicate correlation, and up/down peaksets from DESEQ2/HOMER results. REQUIRES BEDTOOLS TO BE LOADED.
## v3 adds an opt-in stringent re-analysis layer (--canonicalContigs, --center, --aFloor N) that writes a stringent_* subdir alongside the native outputs; native outputs are unchanged. ##
## Revised 2026-10-11: volcano gene-label annotations doubled 5 -> 10 pt (_LABEL_FONTSIZE) to match the default axis label/tick size. ##
## Revised 2026-10-11: stringent_*/ also writes full_volcanoPlot (stringent volcano + -r overlays + --labelSpecific labels, on M_call). ##
import os
import re
import sys
import gzip
import subprocess
import pandas as pd
import numpy as np
import argparse
import matplotlib.pyplot as plt
from scipy.stats import linregress, spearmanr
from adjustText import adjust_text
from urllib.request import urlretrieve
import warnings
import requests
from tqdm import tqdm

if not hasattr(np, "Inf"):
    np.Inf = np.inf  # restore alias removed in NumPy 2.0 for legacy adjustText

"""
Plots Volcano Plot given file from DiffPeak.py or DiffGenes.py output. Additionally outputs down- and up- regulated regions based on LogFC and qVal as well as a Replicate correlation dot plot. If a BED-like file containing regions of interest is provided, additional outputs include A separate volcano file including only those regions, up- and down- regulated region outputs, and a raw intersection data file. hg19.
"""

# ---------------------------------------------------------------------------
# Colorblind-safe palettes (Okabe-Ito) -- locked ETD figure convention.
# Direction encoding is applied to every volcano/MA differential plot so a
# given category always reads the same color across the thesis. Direction is
# deliberately kept off the occupancy-class hues (#0072B2, #D55E00) so the two
# encodings can never collide in a reader's eye.
# ---------------------------------------------------------------------------
DIRECTION_COLORS = {
    "increased": "#009E73",   # bluish green
    "decreased": "#56B4E9",   # sky blue
    "ns":        "#DDDDDD",   # light grey
}

# Occupancy-class palette, kept here as the single source of truth even though
# this script draws no class-colored series itself; documenting it makes the
# "different from these" constraint on the highlight hues explicit and checkable.
OCCUPANCY_CLASS_COLORS = {
    "co-localized": "#CC79A7",  # reddish purple
    "bcl11a_only":  "#0072B2",  # blue
    "gata1_only":   "#D55E00",  # vermillion
    "atac_only":    "#999999",  # grey
}

# Optional region-file highlight overlays (the --regions tracks). These hues are
# the only Okabe-Ito colors left once both palettes above are reserved, so each
# slot also carries a distinct marker shape and a thin dark edge: identity never
# rests on color alone (ETD: color is never the sole categorical cue) and the
# pale yellow stays legible on white. (color, marker) in slot order tName1/2/3.
HIGHLIGHT_STYLES = [
    ("#E69F00", "D"),  # orange, diamond
    ("#F0E442", "s"),  # yellow, square
    ("#000000", "X"),  # black,  filled x  (marker shape carries identity)
]
_HIGHLIGHT_EDGE = "#222222"

# Significance threshold guide lines: a mid grey that reads as a guide -- darker
# than the ns points (#DDDDDD) but well lighter than the black labels -- drawn
# below the labels (see zorders) so labels and their leaders sit on top of the
# dashes rather than fighting them.
_THRESHOLD_COLOR = "#808080"
_THRESHOLD_ZORDER = 2   # above the scatter cloud (default zorder 1), below labels
_LABEL_ZORDER = 5       # labels + leader lines render on top of everything
_LABEL_FONTSIZE = 10    # gene-label text; matches matplotlib's default axis label/tick size


def _disperse_labels(texts, ax=None):
    """
    Repel matplotlib Text labels so they stop overlapping each other, keeping
    them local to their own points with short leader lines. Built for dense
    volcano plots: labels are pushed off each other and off their anchor dots,
    but movement is bounded so they are NOT flung across the plot into empty
    corners (which produced long crossing leaders and corner pile-ups).

    Wraps adjustText with a moderate, locally-bounded parameter set, trying the
    modern (>= 1.0) signature first and falling back to the legacy (0.8.x)
    signature, then to a minimal call, so it behaves the same whether the
    cluster has the old adjustText (the np.Inf shim above) or a current one.

    Params:
        - texts (list): Text objects to disperse. No-op if empty.
        - ax: target axes (defaults to the current axes).

    Results:
        - the Text objects are moved in place and thin leader lines are added;
          nothing is returned.
    """
    if not texts:
        return
    # Labels (and the leader lines adjustText draws for them) render above the
    # grey threshold lines.
    for _t in texts:
        _t.set_zorder(_LABEL_ZORDER)
    # Avoid only the labeled points themselves (a small set) so a label does not
    # sit on its own dot. Deliberately NOT the whole cloud -- feeding the full
    # cloud in is exactly what shoved every label into the sparse corner.
    xs = [t.get_position()[0] for t in texts]
    ys = [t.get_position()[1] for t in texts]
    arrow = dict(arrowstyle='-', color='#222222', lw=0.5)
    base = dict(x=xs, y=ys)
    if ax is not None:
        base['ax'] = ax
    attempts = [
        # modern adjustText (>= 1.0): local separation, bounded per-step move,
        # gentle pull back toward each point so leader lines stay short.
        dict(force_text=(0.5, 0.8), force_static=(0.1, 0.2), force_pull=(0.02, 0.02),
             force_explode=(0.15, 0.35), expand=(1.2, 1.45), max_move=(18, 18),
             ensure_inside_axes=True, arrowprops=arrow),
        # legacy adjustText (0.8.x): tuple forces + expand_* + only_move.
        dict(force_text=(0.5, 0.8), force_points=(0.15, 0.25),
             expand_text=(1.2, 1.45), expand_points=(1.2, 1.45),
             only_move={'points': 'xy', 'text': 'xy'}, lim=500, arrowprops=arrow),
        # last resort: whatever defaults the installed version has, plus leaders.
        dict(arrowprops=arrow),
    ]
    for kw in attempts:
        try:
            adjust_text(texts, **base, **kw)
            return
        except Exception:
            continue

def check_hbg_label(input_file):
    """
    Checks for obfuscation of HBG1/HBG2 regions within DESEQ2 output. Creates a hbg_promoter file, then modifies the input_file to make it BED-format, and finally finds the intersection between the two using bedtools Intersect. .If the resulting dataframe is empty, it is ignored in plotVolcano(). Intended for use with output from HemTools diffpeak.py. 
    
    Params:
        - input_file (file): modified DESEQ output file being used to plot.
        
    Returns:
        - df (dataFrame): intersected dataframe including information of rows within input_file that intersect with HBG promoter regions, and which promoter intersects with each. Index is HBG promoter label that intersects. Empty if no intersection.
    
    Results:
        - hbg_promoters.bed (file) : #DEBUG. copy of HBG promoter file used to search for obfuscated promoters.
    """
    with open(input_file, 'r') as f:
        #print(input_file)
        column_labels = f.readline().strip().split('\t')  # First line is column headers
    hbg1_found = False
    hbg2_found = False
    column_labels += ['hbg_chr', 'hbg_start', 'hbg_end', 'hbg_name','overlap']
    shell_in = input_file.replace('.tsv', '.bed')
    shell_out = input_file.replace('.tsv', '')
    shell_out = f'{shell_out}_intersect.bed'
    with open('hbg_override_check.sh','w') as sh:
        sh.write("""
        #!/bin/bash
        #echo ""
        #echo "shell script being executed...."
        #echo ""
        if [ "$#" -ne 3 ]; then
            echo "Usage: $0 <input_file> <shell_in> <shell_out>"
            exit 1
        fi
        
        input_file=$1
        shell_in=$2
        shell_out=$3
        
        hbg_promoters="hbg_promoters.bed"
        ##Default promoter window is 2kb
        echo "chr11\t5241401\t5243401\tHBG1\nchr11\t5245100\t5247100\tHBG2" > "$hbg_promoters"
        
        awk '$1 != "-" && $1 !~ /chrUn_/ && $1 !~ /random/' "$input_file" > filtered.tsv
        
        #awk '{ if($5 ~ /^[[:space:]]*$/) $5="NA"; print }' filtered.tsv > temp && mv temp filtered.tsv
        
        awk 'NR > 1 && $1 !~ /^#/ {{for(i=1; i<=NF; i++) printf $i"\\t"; print ""}}' filtered.tsv | sed 's/\t$//' > "$shell_in"
        
        if ! command -v bedtools &> /dev/null; then
            echo "ERROR: bedtools is not installed. Please install bedtools and try again."
            exit 1
        fi
        
        bedtools intersect -a "$shell_in" -b "$hbg_promoters" -wao > "$shell_out"
        
        if [ ! -s "$shell_out" ]; then
            echo "x\tx\tx" >> "$shell_out"
        fi
        
        rm "$shell_in"
        rm filtered.tsv
        #echo ""
        #echo "Shell script executed"
        #echo ""
        """)
    subprocess.call("chmod +x hbg_override_check.sh", shell=True)
    subprocess.call(f"./hbg_override_check.sh {input_file} {shell_in} {shell_out}", shell=True)
    #subprocess.call(f"head {shell_out}", shell=True)
    #subprocess.call(f"wc -l {shell_out}", shell=True)
    #subprocess.call(f"rm hbg_override_check.sh", shell=True)
    #print(os.getcwd())
    with open(shell_out, 'r') as f:
        text = f.readline().strip().split('\t')[0]
    if text.startswith('x'):
        return None
    df = pd.read_csv(shell_out, sep='\t',header=None)
    #print(column_labels)
    df.columns=column_labels
    df = df[df['overlap'] != 0]
    #print(df)
    df = df.loc[df.groupby('hbg_name')['overlap'].idxmax()]
    df = df.set_index('hbg_name')
    #print(df)
    if 'HBG1' in df.index:
        hbg1_found = True
    if 'HBG2' in df.index:
        hbg2_found = True
    return df, hbg1_found, hbg2_found
    

def convert_scientific_to_standard(input_file, output_file):
    """
    Converts scientific notation fields in file, if found, to standard notation.
    
    Params:
        - input_file (file): file with or without scientific notation within numeric fields
    
    Results:
        - output_file (file): file without scientific notation
    """
    sci_notation_regex = re.compile(r'([+-]?\d+(\.\d*)?[eE][+-]?\d+)')
    with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
        for line in infile:
            # Split the line by tabs to handle each field
            fields = line.strip().split('\t')
            # Process each field in the line
            for i, field in enumerate(fields):
                if sci_notation_regex.match(field):  # Check if the value is in scientific notation
                    try:
                        # Convert the scientific notation value to float and then to standard format
                        num = float(field)
                        fields[i] = f'{num:.10f}'  # Format to standard decimal with 10 decimal places
                    except ValueError:
                        pass  # If it can't be converted, leave it as is
            # Join the fields back into a tab-delimited line and write to the output file
            outfile.write('\t'.join(fields) + '\n')
            

def ensure_gtf_file(gtf_path):
    """
    Ensure that the UCSC refGene GTF file exists locally by downloading it if necessary.

    Params:
        - gtf_path (str): The path where the UCSC refGene GTF file should be saved. This is a gzip-compressed file (e.g., 'hg19.refGene.gtf.gz').

    Returns:
        - None: This function performs file downloading and saving but does not return any value.
    
    Notes:
        - If the file already exists at the specified path, no action is taken.
        - The function uses the UCSC GoldenPath database for downloading the GTF file.
    """
    if not os.path.exists(gtf_path):
        url = 'https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/genes/hg19.refGene.gtf.gz'
        with requests.get(url, stream=True) as response:
            response.raise_for_status()
            with open(gtf_path, 'wb') as f:
                for chunk in response.iter_content(chunk_size=8192):
                    if chunk:
                        f.write(chunk)
                    
def build_transcript_lookup(gtf_path):
    """
    Parse UCSC refGene GTF file to create a transcript lookup map. Dictionary built in order to significantly reduce runtime, where keys are transcript IDs and values are tuples containing corresponding gene name and strand information. 

    Params:
        - gtf_path (str): Path to the UCSC refGene GTF file (gzipped).
    
    Returns:
        - transcript_map (dict): A dictionary where the keys are transcript IDs (e.g., 'NM_006625'), and the values are tuples containing the gene name and strand. Example: {'NM_006625': ('GeneA', '+')}
    """
    transcript_map={}
    with gzip.open(gtf_path,'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields=line.strip().split('\t')
            if len(fields) < 9 or fields[2]!='transcript':
                continue
            strand=fields[6]
            attributes_field=fields[8]
            attributes={}
            for attr in attributes_field.split(';'):
                if attr.strip():
                    key_value=attr.strip().split(' ')
                    if len(key_value)>=2:
                        key=key_value[0]
                        value=key_value[1].strip('"')
                        attributes[key]=value
            transcript_id=attributes.get('transcript_id')
            if transcript_id:
                gene_name=attributes.get('gene_name') or attributes.get('gene_id') or 'Unknown_gene'
                transcript_map[transcript_id]=(gene_name,strand)
    if debug:
        with open('debug_transcript_map.txt','w')as f:
            for transcript_id, (gene_name, strand) in transcript_map.items():
                f.write(f"{transcript_id}\t{gene_name}\t{strand}\n")
    return transcript_map

            
def fetch_gene_info(header_row, transcript_map):
    """
    Extract gene name from UCSC refGene GTF based on FASTA header's transcript ID.
    
    Params:
        - header_row (str): Full FASTA header (e.g. '>NM_006625_up_1000_chr...')
        - Transcript_map (dict): dictionary indicating gene_name matches to FASTA file header rows
    
    Returns:
        - result (tuple): gene name and strand of query match, else ('Unknown_gene','.')  
    """
        
    if debug:
        print("ACCESSING GENE INFO")
    match = re.match(r'^>([A-Z]{2}_[0-9]+)', header_row)
    if not match:
        return 'Unknown_gene', '.'
    query_id=match.group(1)
    result=transcript_map.get(query_id, ('Unknown_gene', '.'))
    return result
    

def download_extract_promoter(faPath,bedPath, promoter_window, download=True):
    """
    Download and extract the promoter regions of chosen window from UCSC.
    
    Params:
        - faPath (str): Name of fasta promoter file.
        - bedPath (str): Name of promoter bed file.
        - promoterWindow (int): Length of promoter window (1000, 2000, or 5000).
        - download (bool): Download the fasta file from UCSC.
        
    Function Calls:
        - ensure_gtf_file(): Check if gtf file exists. If not, download it.
        - build_transcript_map(): Build dictionary to allow quick match of gtf file values with FASTA file values.
        - fetch_gene_info(): Grabs gene name and strand info from UCSC annotation file. Required to ensure gene names match.
    
    Results:
        - upstream{promoter_window}.bed (file): Final promoter bed file indicating chrom/start/end/gene_name/strand
    """
    if debug:
        print("DOWNLOADING OR EXTRACTING PROMOTER INFO")
    if download:
        if debug:
            print("DOWNLOADING FILE")
        url=f'https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/upstream{promoter_window}.fa.gz'
        localPath=os.path.expanduser(f'~/upstream{promoter_window}.fa.gz')
        with requests.get(url, stream=True) as response:
            response.raise_for_status()
            with open(localPath, 'wb') as f:
                for chunk in response.iter_content(chunk_size=8192):
                    if chunk:
                        f.write(chunk)
        subprocess.call(f"gunzip {localPath}", shell=True)
        
    gtf_path = os.path.expanduser('~/hg19.refGene.gtf.gz')
    ensure_gtf_file(gtf_path)
    transcript_map = build_transcript_lookup(gtf_path)
    print("Writing promoter bed file. This will only need to be done once for the selected promoter window.")
    
    with open(faPath, 'r') as fasta_file, open(bedPath, 'w') as bed_file:
        header = None
        total_lines = sum(1 for _ in open(faPath, 'r'))

        for line in tqdm(fasta_file, total=total_lines, desc="Checking Promoters"):
            if line.startswith('>'):
                header = line.strip()
                match = re.search(r'(\w+):(\d+)-(\d+)', line)
                if match:
                    chrom = match.group(1)
                    start = int(match.group(2))
                    end = int(match.group(3))
                    gene_name, strand = fetch_gene_info(header, transcript_map)
                    bed_file.write(f'{chrom}\t{start}\t{end}\t{gene_name}\t{strand}\n')
        

def _pickSingleLabel(rows, use_pval):
    """
    Reduce a list of candidate rows for one gene to the single most significant,
    so --onlyOneLabel emits one label per gene. Called only if --onlyOneLabel used
    in input arguments.

    Params:
        - rows (list): candidate rows (pandas Series) for a single gene symbol.
        - use_pval (bool): True if labeling against raw p (-p), False for adj_pVal.

    Results:
        - list containing the one row with the smallest p-value, or the input
          unchanged if it holds fewer than two rows.
    """
    if not rows or len(rows) < 2:
        return rows
    col = 'pVal' if use_pval else 'adj_pVal'
    try:
        return [min(rows, key=lambda r: float(r[col]))]
    except (KeyError, TypeError, ValueError):
        return rows[:1]


def ensureOneLabel(gene_info, promoter_window=2000): #default 2kb promoter window
    """
    Check if the gene annotation intersects with its promoter region. Called only if --labelPromoterOnly used in input arguments.
    
    Params:
        - gene_info (pd.Series): Information about the gene, including its start and end coordinates.
        - promoter_window (int): The size of the promoter region (default is 1000 bp upstream).
    
    Function Calls:
        - download_extract_promoter(): if a promoter file is not accessible in the root directory, it is downloaded and Formatted.
    
    Returns:
        - (bool): True if the gene intersects the promoter region, otherwise False.
    """
    if debug:
        print()
        print()
        print("ENSURING SINGLE LABEL")
        print()
        print()
    bedPath=os.path.expanduser(f'~/upstream{promoter_window}.bed')
    faPath=os.path.expanduser(f'~/upstream{promoter_window}.fa')
    if not os.path.exists(bedPath):
        if not os.path.exists(faPath) or os.path.getsize(faPath)==0:
            download_extract_promoter(faPath, bedPath, promoter_window, download=True)
        else:
            download_extract_promoter(faPath, bedPath, promoter_window, download=False)
    if os.path.getsize(bedPath)==0:
        download_extract_promoter(faPath, bedPath, promoter_window, download=False)
    gene_start=gene_info['start']
    gene_end=gene_info['end']
    gene_chrom=gene_info['chrom']
    with open(bedPath,'r') as bed:
        for line in bed:
            bed_chrom, bed_start, bed_end, _, _=line.strip().split('\t')
            bed_start, bed_end=int(bed_start), int(bed_end)
            if bed_chrom == gene_chrom and gene_start <= bed_end and gene_end>=bed_start:
                return True
                
    return False
    #hemSubPromoters = [('chr11', 5243401, 5244073, 'HBG1', '-'), ('chr11', 5246267, 5246888, 'HBG2', '-'),
    #                    ('chr11', 5226000, 5226800, 'HBB', '-'), ('chr16', 21180000, 21181000, 'HBA1', '-'),
    #                    ('chr16', 21176000, 21178000, 'HBA2', '-'), ('chr16', 21155000, 21156000, 'HBZ', '-')]
    #promoters=pd.DataFrame(hemSubPromoters, columns=['chrom', 'start', 'end', 'geneName','strand'])
    #gene_start = gene_info['start'].iloc[0] if isinstance(gene_info['start'], pd.Series) else gene_info['start']
    #gene_end = gene_info['end'].iloc[0] if isinstance(gene_info['end'], pd.Series) else gene_info['end']    # Define the promoter region as 1kb upstream from the gene start
    #promoter_start = gene_start - promoter_window
    #promoter_end = gene_start + promoter_window
    # Check if the gene overlaps with the promoter region
    # The gene should overlap if any part of it is within the promoter region
    #if gene_start <= promoter_end and gene_end >= promoter_start:
    #   return True
    #return False

def plotHighlight(highlight,color_,xl,xr,yl,yu,name,count_,file2=None,marker_='o'):
    """
    Create secondary Volcano plot using only a highlight file, using the same graph parameters as the original volcano plot.
    
    Params:
        - highlight (DataFrame): dataframe indicating dots to be highlighted on Volcanoplot based on region file provided
        - color_: color of plot 
        - xl (float): x left limit based on axis limits from original Volcano plot
        - xr (float): x right limit based on axis limits from original Volcano plot
        - yl (float): y lower limit based on axis limits from original Volcano plot
        - yu (float): y upper limit based on axis limits from original Volcano plot
        
    Function Calls:
        - check_hbg_label(): if --noOverrideHBG enabled, calls this function to search for potentially obfuscated HBG1/HBG2 regions within modified DESEQ2 file. Results in altered labeling scheme.
    
    Results:
        - highlighted_{tNameX}.pdf (file): volcano scatterplot showing only regions provided within input arguments. {tNameX} indicates the name of the region file provided. Thresholds defined by -lt and -pt in input arguments.
        - up_highlighted_{name}.tsv (file): BED-format tab-delimited file indicating values and locations of up-regulated rows that intersect region file(s) provided (or genes, if --dge). {name} indicates region file represented.
        - down_highlighted_{name}.tsv (file): BED-format tab-delimited file indicating values and locations of down-regulated rows that intersect region file(s) provided (or genes, if --dge). {name} indicates region file represented.
    """
    #print("PLOTTING HIGHLIGHT")

    plt.clf()
    #highlight.columns=['chrom','start','end','strand','geneName','backgroundrep1TagDensity','backgroundrep2TagDensity','treatrep1TagDensity','treatrep2TagDensity','logFC','pVal','adj_pVal','background_avgTD','treat_avgTD','chrom2','start2','end2','overlap']
    if debug:
        print(highlight)
    if not p:
        down=highlight[(highlight['logFC']<=-(lfc_thresh))&(highlight['adj_pVal']<=fdr_thresh)]
        up=highlight[(highlight['logFC']>=lfc_thresh)&(highlight['adj_pVal']<=fdr_thresh)]
    if p:
        down=highlight[(highlight['logFC']<=-(lfc_thresh))&(highlight['pVal']<=fdr_thresh)]
        up=highlight[(highlight['logFC']>=lfc_thresh)&(highlight['pVal']<=fdr_thresh)]

    up.to_csv(f'up_highlighted_{name}.tsv',sep='\t', index=False)
    up.to_csv(f'up_highlighted_{name}.bed',sep='\t', index=False, header=False)
    down.to_csv(f'down_highlighted_{name}.tsv',sep='\t', index=False)
    down.to_csv(f'down_highlighted_{name}.bed',sep='\t', index=False, header=False)
    if p:
        plt.scatter(x=highlight['logFC'],y=highlight['pVal'].apply(lambda x:-np.log10(x)),s=6,label=name,color=color_,marker=marker_,edgecolors=_HIGHLIGHT_EDGE,linewidths=0.3)
    else:
        plt.scatter(x=highlight['logFC'],y=highlight['adj_pVal'].apply(lambda x:-np.log10(x)),s=6,label=name,color=color_,marker=marker_,edgecolors=_HIGHLIGHT_EDGE,linewidths=0.3)
    # Titleless by default (the caption carries the description); a title appears
    # only if --title was explicitly provided.
    if title is not None:
        plt.title(title)
    if lab or spec is not None:
        up=up.set_index('geneName')
        down=down.set_index('geneName')
        if p:
            up=up.sort_values(by=['pVal'],ascending=True)
            down=down.sort_values(by=['pVal'],ascending=True)
        else:
            up=up.sort_values(by='adj_pVal',ascending=True)
            down=down.sort_values(by='adj_pVal',ascending=True)
        if debug:
            print("UP-REG")
            print(up['logFC'].head(),up['adj_pVal'].head())
            print()
            print("DOWN-REG")
            print(down['logFC'].head(),down['adj_pVal'].head())
        # Accumulate every label first, then run one dispersion pass at the end of
        # this block (the old per-group adjust_text calls fought each other).
        textsUp, textsDown, specLab = [], [], []
        if lab:
            down_head=down.head(n=labNum)
            up_head=up.head(n=labNum)
            for i,r in up_head.iterrows():
                if p:
                    textsUp.append(plt.text(x=r['logFC'],y=-np.log10(r['pVal']),s=i,fontsize=_LABEL_FONTSIZE))
                else:
                    textsUp.append(plt.text(x=r['logFC'],y=-np.log10(r['adj_pVal']),s=i,fontsize=_LABEL_FONTSIZE))
            for i,r in down_head.iterrows():
                if p:
                    textsDown.append(plt.text(x=r['logFC'],y=-np.log10(r['pVal']),s=i,fontsize=_LABEL_FONTSIZE))
                else:
                    textsDown.append(plt.text(x=r['logFC'],y=-np.log10(r['adj_pVal']),s=i,fontsize=_LABEL_FONTSIZE))
        if spec is not None:
            contains_hbg1 = (file2['geneName'] == 'HBG1').any()
            contains_hbg2 = (file2['geneName'] == 'HBG2').any()
            file3 = file2.set_index('geneName')
            specLab = []
            if override==True:
                hbg_override, hbg1_found, hbg2_found = check_hbg_label('temp2_labeled.tsv')
            for k in spec:
                try:
                    gene_info = file3.loc[k]
                    X = gene_info['logFC']
                except KeyError:
                    continue
                if k == 'TEST': #test row from add_test_row.sh
                    #print(f"Plotting and labeling {k}")
                    gene_info=file3.loc[k]
                    X = gene_info['logFC']
                    if p:
                        Y = gene_info['pVal']
                    else:
                        Y = gene_info['adj_pVal']
                    if isinstance(X, pd.Series):
                        X = X.values[0]  # Get the first element if it's a Series
                    if isinstance(Y, pd.Series):
                        Y = Y.values[0]  # Get the first element if it's a Series
                    #print(f"X: {X}, Y: {Y}, gene: {k}")  # Debugging line
                    plt.scatter(x=X, y=-np.log10(Y), s=4, color='black')
                    specLab.append(plt.text(x=X, y=-np.log10(Y), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
                    #print("CONTINUING...")
                    continue
                if k == 'HBG1' and override==True and contains_hbg1==False:
                    if hbg_override is None or hbg1_found == False:
                        continue
                    hbg1 = hbg_override.loc['HBG1']
                    X = hbg1['logFC']
                    if p:
                        Y = hbg1['pVal']
                    else:
                        Y = hbg1['adj_pVal']
                    if isinstance(X, pd.Series):
                        for xi, yi in zip(X, Y):  # Iterate over each pair of X and Y values
                            specLab.append(plt.text(x=float(xi), y=-np.log10(float(yi)), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
                    else:
                        specLab.append(plt.text(x=float(X), y=-np.log10(float(Y)), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
                    continue
                if k == 'HBG2' and override==True and contains_hbg2==False:
                    if hbg_override is None or hbg2_found == False:
                        continue
                    hbg2 = hbg_override.loc['HBG2']
                    X = hbg2['logFC']
                    if p:
                        Y = hbg2['pVal']
                    else:
                        Y = hbg2['adj_pVal']
                    if isinstance(X, pd.Series):
                        for xi, yi in zip(X, Y):  # Iterate over each pair of X and Y values
                            specLab.append(plt.text(x=float(xi), y=-np.log10(float(yi)), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
                    else:
                        specLab.append(plt.text(x=float(X), y=-np.log10(float(Y)), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
                    continue
                if prom:  # Check if promoter intersection is enabled
                    #print("PROMOTER INTERSECTION ENABLED")
                    intersecting_rows = []
                    if isinstance(gene_info, pd.DataFrame):
                        for index,gene in gene_info.iterrows():
                            promoter_intersects = ensureOneLabel(gene,promWindow)
                            if promoter_intersects:
                                intersecting_rows.append(gene)
                            if not intersecting_rows:  # Skip if no intersections
                                continue
                    else:
                        promoter_intersects = ensureOneLabel(gene_info,promWindow)
                        if promoter_intersects:
                            intersecting_rows.append(gene_info)
                        else:
                            continue
                        if not intersecting_rows:  # Skip if no intersections
                            continue
                    if onlyOne:
                        intersecting_rows = _pickSingleLabel(intersecting_rows, p)
                    for row in intersecting_rows:
                        # Plotting the intersecting gene info
                        X = row['logFC']
                        if p:
                            Y = row['pVal']
                        else:
                            Y = row['adj_pVal']
                        plt.scatter(x=X, y=-np.log10(Y), s=4, color='black')
                        #print(f"Plotted: {k}, X: {X}, Y: {Y}")
                        specLab.append(plt.text(x=X, y=-np.log10(Y), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
                else:  # If promoter intersection is not enabled, handle the plotting
                    if isinstance(X, pd.Series):  # Multiple X values found
                        if p:
                            Y = file3.loc[k, 'pVal']
                        else:
                            Y = file3.loc[k, 'adj_pVal']
    
                        if isinstance(Y, pd.Series):  # Multiple Y values
                            _pairs = list(zip(X, Y))
                            if onlyOne and len(_pairs) > 1:
                                _pairs = [min(_pairs, key=lambda xy: float(xy[1]))]
                            for xi, yi in _pairs:  # Iterate over each pair of X and Y values
                                specLab.append(plt.text(x=float(xi), y=-np.log10(float(yi)), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
                        else:  # This case should ideally never occur
                            for xi in X:
                                plt.text(x=float(xi), y=-np.log10(float(Y)), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold')
                    else:  # If only one instance of X
                        if p:
                            Y = file3.loc[k, 'pVal']
                        else:
                            Y = file3.loc[k, 'adj_pVal']
                        plt.scatter(x=X, y=-np.log10(Y), s=4, color='black')
                        #print(f"Plotted: {k}, X: {X}, Y: {Y}")
                        specLab.append(plt.text(x=X, y=-np.log10(Y), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
        # One dispersion pass over every label (auto + specific): separate labels
        # from each other and keep them local to their points, short leaders.
        _all_texts = textsUp + textsDown + specLab
        if _all_texts:
            _disperse_labels(_all_texts)
    plt.xlabel('logFC')
    if p:
        plt.ylabel('-log(p-val)')
    else:
        plt.ylabel('-logFDR')
    plt.xlim(xl,xr)
    plt.ylim(yl,yu)
    plt.axvline(-(lfc_thresh),color=_THRESHOLD_COLOR,linestyle='--',alpha=0.9,zorder=_THRESHOLD_ZORDER)
    plt.axvline(lfc_thresh,color=_THRESHOLD_COLOR,linestyle='--',alpha=0.9,zorder=_THRESHOLD_ZORDER)
    plt.axhline(-(np.log10(fdr_thresh)),color=_THRESHOLD_COLOR,linestyle='--',alpha=0.9,zorder=_THRESHOLD_ZORDER)
    handles, labels = plt.gca().get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    plt.legend(by_label.values(), by_label.keys(), fontsize=8)
    plt.savefig(f'highlighted_{name}.pdf',format='pdf')
    plt.savefig(f'highlighted_{name}.png',format='png')

def plotVolcano(file2,labNum,highlight=None):
    """
    Creates Volcano plot using file.
    
    Params:
        - file2 (file): dataframe output from diffExpress()
        - labNum (int): number of labels to be added to Volcano Plot
        - highlight (dataframe): dataframe indicating dots to be highlighted on Volcanoplot based on region file provided.
        
    Function Calls:
        - plotHighlight(): Passes region file(s) to be plotted alone, if applicable. Called using same dimensions and thresholds used within this function. 
        - check_hbg_label(): if --noOverrideHBG not disabled, calls this function to search for potentially obfuscated HBG1/HBG2 regions within modified DESEQ2 file. Results in altered labeling scheme.
        
    Results:
        - volcanoPlot.pdf (file): volcano scatterplot indicating up- and down- regulated regions (or genes, if --dge) as well as which regions correspond to the region files provided in the input arguments (if applicable). Thresholds defined by -pt and -lt input arguments.
        - up_regulated.tsv (file): BED-format file listing matrix information for all up-regulated regions defined by -pt and -lt.
        - down_regulated.tsv (file): BED-format file listing matrix information for all down-regulated regions defined by -pt and -lt.
    """
    def _plot_hset(hset, label, color, marker='o'):
        """
        Plots highlight set on volcano plot.
        
        Params:
            - hset: highlight set to be plotted on volcano plot
            - label: Label of highlighted set
            - color: Color to be plotted
            - marker: Marker shape; a per-slot shape so overlays stay distinguishable
                      from each other without relying on color alone (ETD).
            
        Results:
            - volcanoPlot.pdf includes highlights of regions input via args
        """
        if hset is None or hset.empty:
            return
        # Overlays sit on top of the ns/up/down cloud; a larger shaped marker with a
        # thin dark edge keeps the shape readable and the pale yellow slot legible.
        if p:
            plt.scatter(x=hset['logFC'], y=hset['pVal'].apply(lambda x: -np.log10(x)), s=16, label=label,
                        color=color, marker=marker, edgecolors=_HIGHLIGHT_EDGE, linewidths=0.4)
        else:
            plt.scatter(x=hset['logFC'], y=hset['adj_pVal'].apply(lambda x: -np.log10(x)), s=16, label=label,
                        color=color, marker=marker, edgecolors=_HIGHLIGHT_EDGE, linewidths=0.4)
    #print("PLOTTING VOLCANO")
    if debug:
        sys.stdout.write(f"ENTER PLOTTING FUNCTION -- HIGHLIGHT = {highlight}\n")
        #print("\t\tHIGHLIGHT ONE")
        #print(highlight[0])
        #print("\t\tHIGHLIGHT TWO")
        #print(highlight[1])
    if dge:
        if p:
            file2=file2[file2['pVal'].notna()]
            #print(file2.dtypes)
        else:
            file2=file2[file2['logFC'].notna()]
    if p:
        plt.scatter(x=file2['logFC'],y=file2['pVal'].apply(lambda x:-np.log10(x)),s=1,label='Not significant',color=DIRECTION_COLORS['ns'])
        down=file2[(file2['logFC']<=-(lfc_thresh))&(file2['pVal']<=fdr_thresh)]
        up=file2[(file2['logFC']>=lfc_thresh)&(file2['pVal']<=fdr_thresh)]
        plt.scatter(x=down['logFC'],y=down['pVal'].apply(lambda x:-np.log10(x)),s=3,label='Down-regulated',color=DIRECTION_COLORS['decreased'])
        plt.scatter(x=up['logFC'],y=up['pVal'].apply(lambda x:-np.log10(x)),s=3,label='Up-regulated',color=DIRECTION_COLORS['increased'])
    else:
        plt.scatter(x=file2['logFC'],y=file2['adj_pVal'].apply(lambda x:-np.log10(x)),s=1,label='Not significant',color=DIRECTION_COLORS['ns'])
        down=file2[(file2['logFC']<=-(lfc_thresh))&(file2['adj_pVal']<=fdr_thresh)]
        up=file2[(file2['logFC']>=lfc_thresh)&(file2['adj_pVal']<=fdr_thresh)]
        plt.scatter(x=down['logFC'],y=down['adj_pVal'].apply(lambda x:-np.log10(x)),s=3,label='Down-regulated',color=DIRECTION_COLORS['decreased'])
        plt.scatter(x=up['logFC'],y=up['adj_pVal'].apply(lambda x:-np.log10(x)),s=3,label='Up-regulated',color=DIRECTION_COLORS['increased'])
    down.to_csv('down_regulated.tsv',sep='\t',index=False)
    up.to_csv('up_regulated.tsv',sep='\t',index=False)
    plt.xlabel('logFC')
    if p:
        plt.ylabel('-log(p-val)')
    else:
        plt.ylabel('-logFDR')
    plt.axvline(-(lfc_thresh),color=_THRESHOLD_COLOR,linestyle='--',alpha=0.9,zorder=_THRESHOLD_ZORDER)
    plt.axvline(lfc_thresh,color=_THRESHOLD_COLOR,linestyle='--',alpha=0.9,zorder=_THRESHOLD_ZORDER)
    plt.axhline(-(np.log10(fdr_thresh)),color=_THRESHOLD_COLOR,linestyle='--',alpha=0.9,zorder=_THRESHOLD_ZORDER)
    plt.legend(fontsize=8)
    #base=plt.figure()
    plt.savefig('base_volcanoPlot.pdf',format='pdf')
    plt.savefig('base_volcanoPlot.png',format='png')
    if highlight is not None:
        if not isinstance(highlight, list):
            highlights = [highlight]
        else:
            highlights = highlight
        if len(highlights) >= 1:
            _plot_hset(highlights[0], tName1, HIGHLIGHT_STYLES[0][0], HIGHLIGHT_STYLES[0][1])
        if len(highlights) >= 2:
            _plot_hset(highlights[1], tName2, HIGHLIGHT_STYLES[1][0], HIGHLIGHT_STYLES[1][1])
        if len(highlights) >= 3:
            _plot_hset(highlights[2], tName3, HIGHLIGHT_STYLES[2][0], HIGHLIGHT_STYLES[2][1])
        #if len(highlight) == 3:
        #    if p:
        #        plt.scatter(x=highlight[0]['logFC'],y=highlight[0]['pVal'].apply(lambda x:-np.log10(x)),s=3,label=tName1,color='orange')
        #        plt.scatter(x=highlight[1]['logFC'],y=highlight[1]['pVal'].apply(lambda x:-np.log10(x)),s=3,label=tName2,color='green')
        #        plt.scatter(x=highlight[2]['logFC'],y=highlight[2]['pVal'].apply(lambda x:-np.log10(x)),s=3,label=tName3,color='purple')
        #    else:
        #        plt.scatter(x=highlight[0]['logFC'],y=highlight[0]['adj_pVal'].apply(lambda x:-np.log10(x)),s=3,label=tName1,color='orange')
        #        plt.scatter(x=highlight[1]['logFC'],y=highlight[1]['adj_pVal'].apply(lambda x:-np.log10(x)),s=3,label=tName2,color='green')
        #        plt.scatter(x=highlight[2]['logFC'],y=highlight[2]['adj_pVal'].apply(lambda x:-np.log10(x)),s=3,label=tName3,color='purple')
        #elif len(highlight) == 2:
        #    if p:
        #        plt.scatter(x=highlight[0]['logFC'],y=highlight[0]['pVal'].apply(lambda x:-np.log10(x)),s=3,label=tName1,color='orange')
        #        plt.scatter(x=highlight[1]['logFC'],y=highlight[1]['pVal'].apply(lambda x:-np.log10(x)),s=3,label=tName2,color='green')
        #    else:
        #        plt.scatter(x=highlight[0]['logFC'],y=highlight[0]['adj_pVal'].apply(lambda x:-np.log10(x)),s=3,label=tName1,color='orange')
        #        plt.scatter(x=highlight[1]['logFC'],y=highlight[1]['adj_pVal'].apply(lambda x:-np.log10(x)),s=3,label=tName2,color='green')
        #else:
        #    if p:
        #        plt.scatter(x=highlight['logFC'],y=highlight['pVal'].apply(lambda x:-np.log10(x)),s=3,label=tName1,color='orange')
        #    else:
        #        plt.scatter(x=highlight['logFC'],y=highlight['adj_pVal'].apply(lambda x:-np.log10(x)),s=3,label=tName1,color='orange')
    # Final volcano is titleless by default so the thesis caption carries the
    # description; a title appears only if --title was explicitly provided.
    if title is not None:
        plt.title(title)
    if lab or spec is not None:
        up=up.set_index('geneName')
        down=down.set_index('geneName')
        if p:
            up=up.sort_values(by='pVal',ascending=True)
            down=down.sort_values(by='pVal',ascending=True)
        else:
            up=up.sort_values(by='adj_pVal',ascending=True)
            down=down.sort_values(by='adj_pVal',ascending=True)
        if debug:
            print("\nUP-REG")
            print(up['logFC'].head(),up['adj_pVal'].head())
            print()
            print("DOWN-REG")
            print(down['logFC'].head(),down['adj_pVal'].head())
        # Accumulate every label first, then run one dispersion pass at the end of
        # this block. The old per-group adjust_text calls fought each other and
        # left labels overlapping near the origin.
        textsUp, textsDown, specLab = [], [], []
        if lab:
            down_head=down.head(n=labNum)
            up_head=up.head(n=labNum)
            for i,r in up_head.iterrows():
                if p:
                    textsUp.append(plt.text(x=r['logFC'],y=-np.log10(r['pVal']),s=i,fontsize=_LABEL_FONTSIZE))
                else:
                    textsUp.append(plt.text(x=r['logFC'],y=-np.log10(r['adj_pVal']),s=i,fontsize=_LABEL_FONTSIZE))
            for i,r in down_head.iterrows():
                if p:
                    textsDown.append(plt.text(x=r['logFC'],y=-np.log10(r['pVal']),s=i,fontsize=_LABEL_FONTSIZE))
                else:
                    textsDown.append(plt.text(x=r['logFC'],y=-np.log10(r['adj_pVal']),s=i,fontsize=_LABEL_FONTSIZE))
        if spec is not None:
            contains_hbg1 = (file2['geneName'] == 'HBG1').any()
            contains_hbg2 = (file2['geneName'] == 'HBG2').any()
            contains_test = (file2['geneName'] == 'TEST').any()
            file3 = file2.set_index('geneName')
            specLab = []
            if override==True:
                hbg_override, hbg1_found, hbg2_found = check_hbg_label('temp2_labeled.tsv')
            for k in spec:
                try:
                    gene_info = file3.loc[k]
                    X = gene_info['logFC']
                    if debug:
                        print("\nFOUND:", k, "VALUE:", X)
                except KeyError:
                    print("NOTE:", k + " not found in dataframe")
                    continue
                if k == 'TEST': #test row from add_test_row.sh
                    #print(f"Plotting and labeling {k}")
                    if contains_test == False:
                        continue
                    gene_info=file3.loc[k]
                    X = gene_info['logFC']
                    if p:
                        Y = gene_info['pVal']
                    else:
                        Y = gene_info['adj_pVal']
                    if isinstance(X, pd.Series):
                        X = X.values[0]  # Get the first element if it's a Series
                    if isinstance(Y, pd.Series):
                        Y = Y.values[0]  # Get the first element if it's a Series
                    #print(f"X: {X}, Y: {Y}, gene: {k}")  # Debugging line
                    plt.scatter(x=X, y=-np.log10(Y), s=4, color='black')
                    specLab.append(plt.text(x=X, y=-np.log10(Y), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
                    #print("CONTINUING...")
                    continue
                if k == 'HBG1' and override==True and contains_hbg1==False:
                    print("\tSearching within dataframe for intersection with HBG1")
                    if hbg_override is None or hbg1_found == False:
                        print("\t\tNo HBG1 intersection found")
                        continue
                    print("\t\tIntersection found")
                    hbg1 = hbg_override.loc['HBG1']
                    X = hbg1['logFC']
                    if p:
                        Y = hbg1['pVal']
                    else:
                        Y = hbg1['adj_pVal']
                    if isinstance(X, pd.Series):
                        for xi, yi in zip(X, Y):  # Iterate over each pair of X and Y values
                            specLab.append(plt.text(x=float(xi), y=-np.log10(float(yi)), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
                    else:
                        specLab.append(plt.text(x=float(X), y=-np.log10(float(Y)), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
                    continue
                if k == 'HBG2' and override==True and contains_hbg2==False:
                    print("\tSearching within dataframe for intersection with HBG2")
                    if hbg_override is None or hbg2_found == False:
                        print("\t\tNo HBG2 intersection found")
                        continue
                    print("\t\tIntersection found")
                    hbg2 = hbg_override.loc['HBG2']
                    X = hbg2['logFC']
                    if p:
                        Y = hbg2['pVal']
                    else:
                        Y = hbg2['adj_pVal']
                    if isinstance(X, pd.Series):
                        for xi, yi in zip(X, Y):  # Iterate over each pair of X and Y values
                            specLab.append(plt.text(x=float(xi), y=-np.log10(float(yi)), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
                    else:
                        specLab.append(plt.text(x=float(X), y=-np.log10(float(Y)), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
                    continue
                if prom:  # Check if promoter intersection is enabled
                    intersecting_rows = []
                    if isinstance(gene_info, pd.DataFrame):
                        for index,gene in gene_info.iterrows():
                            promoter_intersects = ensureOneLabel(gene,promWindow)
                            if promoter_intersects:
                                intersecting_rows.append(gene)
                            if not intersecting_rows:  # Skip if no intersections
                                print(f"No promoter-intersecting rows for gene {k}, skipping.")
                                continue
                    else:
                        promoter_intersects = ensureOneLabel(gene_info,promWindow)
                        if promoter_intersects:
                            intersecting_rows.append(gene_info)
                        else:
                            print(f"{k} does not intersect with promoter region, skipping.")
                            continue
                        if not intersecting_rows:  # Skip if no intersections
                            print(f"No promoter-intersecting rows for gene {k}, skipping.")
                            continue
                    if onlyOne:
                        intersecting_rows = _pickSingleLabel(intersecting_rows, p)
                    for row in intersecting_rows:
                        # Plotting the intersecting gene info
                        X = row['logFC']
                        if p:
                            Y = row['pVal']
                        else:
                            Y = row['adj_pVal']
                        plt.scatter(x=X, y=-np.log10(Y), s=4, color='black')
                        #print(f"Plotted: {k}, X: {X}, Y: {Y}")
                        specLab.append(plt.text(x=X, y=-np.log10(Y), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
                else:  # If promoter intersection is not enabled, handle the plotting
                    if isinstance(X, pd.Series):  # Multiple X values found
                        if debug:
                            print("MULTIPLE X INSTANCES FOUND:", k)
                        if p:
                            Y = file3.loc[k, 'pVal']
                        else:
                            Y = file3.loc[k, 'adj_pVal']
    
                        if isinstance(Y, pd.Series):  # Multiple Y values
                            if debug:
                                print("MULTIPLE Y INSTANCES FOUND:", k)
                            _pairs = list(zip(X, Y))
                            if onlyOne and len(_pairs) > 1:
                                _pairs = [min(_pairs, key=lambda xy: float(xy[1]))]
                            for xi, yi in _pairs:  # Iterate over each pair of X and Y values
                                specLab.append(plt.text(x=float(xi), y=-np.log10(float(yi)), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
                        else:  # This case should ideally never occur
                            for xi in X:
                                print("WARNING: UNEVEN X AND Y. CHECK DATAFRAME.")
                                plt.text(x=float(xi), y=-np.log10(float(Y)), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold')
                    else:  # If only one instance of X
                        if debug:
                            print("ONE INSTANCE OF " + k + " FOUND.")
                        if p:
                            Y = file3.loc[k, 'pVal']
                        else:
                            Y = file3.loc[k, 'adj_pVal']
                        plt.scatter(x=X, y=-np.log10(Y), s=4, color='black')
                        #print(f"Plotted: {k}, X: {X}, Y: {Y}")
                        specLab.append(plt.text(x=X, y=-np.log10(Y), s=k, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
        # One dispersion pass over every label (auto + specific): separate labels
        # from each other and keep them local to their points, short leaders.
        _all_texts = textsUp + textsDown + specLab
        if _all_texts:
            _disperse_labels(_all_texts)
    plt.xlabel('logFC')
    if p:
        plt.ylabel('-log(p-val)')
    else:
        plt.ylabel('-logFDR')
    plt.axvline(-(lfc_thresh),color=_THRESHOLD_COLOR,linestyle='--',alpha=0.9,zorder=_THRESHOLD_ZORDER)
    plt.axvline(lfc_thresh,color=_THRESHOLD_COLOR,linestyle='--',alpha=0.9,zorder=_THRESHOLD_ZORDER)
    plt.axhline(-(np.log10(fdr_thresh)),color=_THRESHOLD_COLOR,linestyle='--',alpha=0.9,zorder=_THRESHOLD_ZORDER)
    plt.legend(fontsize=8)
    plt.savefig('full_volcanoPlot.pdf',format='pdf')
    plt.savefig('full_volcanoPlot.png',format='png')
    if highlight is not None:
        if not isinstance(highlight, list):
            highlights = [highlight]
        else:
            highlights = highlight
        xl, xr = plt.xlim()
        yl, yu = plt.ylim()
        if len(highlights) >= 1:
            plotHighlight(highlights[0], HIGHLIGHT_STYLES[0][0], xl, xr, yl, yu, tName1, 1, file2, marker_=HIGHLIGHT_STYLES[0][1])
        if len(highlights) >= 2:
            plotHighlight(highlights[1], HIGHLIGHT_STYLES[1][0], xl, xr, yl, yu, tName2, 2, file2, marker_=HIGHLIGHT_STYLES[1][1])
        if len(highlights) >= 3:
            plotHighlight(highlights[2], HIGHLIGHT_STYLES[2][0], xl, xr, yl, yu, tName3, 3, file2, marker_=HIGHLIGHT_STYLES[2][1])


    #if highlight is not None:
    #    xl,xr=plt.xlim()
    #    yl,yu=plt.ylim()
    #    if len(highlight) == 2:
    #        plotHighlight(highlight[0],'orange',xl,xr,yl,yu,tName1,1,file2)
    #        plotHighlight(highlight[1],'green',xl,xr,yl,yu,tName2,2,file2)
    #    else:
    #        plotHighlight(highlight,'orange',xl,xr,yl,yu,tName1,1,file2)
    

def plotMA(df,background_col='background_avgTD',treat_col='treat_avgTD',logfc_col='logFC',padj_col='adj_pVal',alpha=0.05,
    figsize=(6, 6),point_size=10,title="MA Plot",symmetric_ylim=True,):
    """
    Generate an MA plot.

    Parameters
    ----------
    df : pandas.DataFrame
        DataFrame containing log2-transformed tag densities and logFC.
    background_col : str
        Column name for background average log2 tag density.
    treat_col : str
        Column name for treatment average log2 tag density.
    logfc_col : str
        Column name for log2 fold change.
    padj_col : str
        Column name for adjusted p-value.
    alpha : float
        Significance threshold for adjusted p-value.
    figsize : tuple
        Figure size.
    point_size : int
        Scatter point size.
    title : str
        Plot title.
    symmetric_ylim : bool
        If True, force symmetric y-axis around 0.
    """
    df = df.copy()
    df['A'] = (df[background_col] + df[treat_col]) / 2
    df['M'] = df[logfc_col]
    df['category'] = 'ns'
    df.loc[(df[padj_col] < alpha) & (df['M'] > 0), 'category'] = 'up'
    df.loc[(df[padj_col] < alpha) & (df['M'] < 0), 'category'] = 'down'
    plt.figure(figsize=figsize)
    subset = df[df['category'] == 'ns']
    plt.scatter(subset['A'],subset['M'],s=point_size,alpha=0.7,color=DIRECTION_COLORS['ns'])
    subset = df[df['category'] == 'up']
    plt.scatter(subset['A'],subset['M'],s=point_size,color=DIRECTION_COLORS['increased'])
    subset = df[df['category'] == 'down']
    plt.scatter(subset['A'],subset['M'],s=point_size,color=DIRECTION_COLORS['decreased'])
    plt.axhline(0, linestyle='--', linewidth=1, color='black')
    if symmetric_ylim:
        max_fc = np.nanmax(np.abs(df['M']))
        plt.ylim(-max_fc, max_fc)
    plt.xlabel('A (mean log2 tag density)')
    plt.ylabel('M (log2 fold change)')
    plt.title(title)
    plt.tight_layout()
    plt.savefig('MA_plot.pdf',format='pdf')
    plt.savefig('MA_plot.png',format='png')
    
    
def diffExpress(file1,region=None,lfc_thresh=None,fdr_thresh=None):
    """
    Format data to make it easier to work with. Additionally identify contents of input file
    
    Params:
        - file1 (str): directory location for input deseq2 result dataframe.
        - region (str): directory location for input regions dataframe.
        - lfc_thresh (float): Log2 Fold Change threshold for up-/down-regulated regions.
        - fdr_thresh (float): False Discovery Rate threshold for up-/down-regulated regions.
    
    Function Calls:
        - convert_scientific_to_standard(): #REMOVED DUE TO LACK OF NECESSITY. Used to convert scientific notation to standard notation before and after bedtools sort and merge.
 
    Returns:
        - file2 (dataframe): modified dataframe pointed to by file1, ready to be plotted.
        - highlight2 (dataframe): file2 regions that intersect with provided region file.
        - back (str): name of background value in LFC and p-value calculations.
        - treat (str): name of treat value in LFC and p-value calculations.
        
    Results:
        - temp.tsv (file): #DEBUG. Copy of input file, to prevent modified originial file.
        - temp2.tsv (file): #DEBUG. Copy of file2 matrix used for plotting functions. 
        - temp3.tsv (file): #DEBUG. Copy of highlight_cut matrix used to determine highlighted regions for plotting functions.
        - temp4.tsv (file): #DEBUG. Copy of second highlight_cut matrix, if two region files provided in input arguments.
        - region_intersect.tsv: #DEBUG. Copy of highlight file for provided regionFile 1, if applicable.
        - region_intersect_2.tsv: #DEBUG. Copy of highlight file for provided regionFile 2, if applicable.
    """
    #print("DIFF EXPRESS")
    highlight_2=None
    if debug:
        sys.stdout.write("ENTER DIFFEXPRESS")
        subprocess.call("head {0}".format(file1),shell=True)
    subprocess.call("cp {0} temp.tsv".format(file1),shell=True)
    with open('temp.tsv') as f:
        line = f.readline().strip('\n')
    #proc=subprocess.Popen("head -n 1 temp.tsv",shell=True,stdout=subprocess.PIPE)
    #line = proc.stdout.read()
    if debug:
        sys.stdout.write('\n')
        print(line)
        sys.stdout.write('\n')
    #line=subprocess.check_output("head -n 1 temp.tsv")
    global t1,t2,backlist,treatlist
    if dge:
        file=pd.read_csv('temp.tsv',sep=',')
        #print(file.head())
        type1=file.columns[6].split('_')[1]
        #print("TYPE1:",type1)
        type2=file.columns[8].split('_')[1]
        t1=[file.columns[6],file.columns[9]]
        #print("T1:",t1)
        t2=[file.columns[8], file.columns[7]]
        #print("T2",t2)
        #print("TYPE2:",type2+'\n')
        file.columns=['targetID','pVal','adj_pVal','geneName','num_agg','X','treatrep1TagDensity','treatrep2TagDensity','backgroundrep1TagDensity','backgroundrep2TagDensity','treat_avgTD','background_avgTD','logFC']
        if debug:
            print(file.head())
        file2=file[['pVal','adj_pVal','geneName','backgroundrep1TagDensity','backgroundrep2TagDensity','treatrep1TagDensity','treatrep2TagDensity','logFC','treat_avgTD','background_avgTD']]
        num_cols = ['pVal', 'adj_pVal', 'treatrep1TagDensity', 'treatrep2TagDensity',
                    'backgroundrep1TagDensity', 'backgroundrep2TagDensity', 'treat_avgTD',
                    'background_avgTD', 'logFC']

        for col in num_cols:
            file2[col] = pd.to_numeric(file2[col], errors='coerce')
        #print("CHECK FIRST 20 VALS")
        #print(file2['pVal'].head(20))   # Check first 20 values
        #print("CHECK FLOAT64")
        #print(file2['pVal'].dtypes)     # Should be float64
        #print("CHECK NUMBER OF NA")
        #print(file2['pVal'].isna().sum())
    else:
        file=pd.read_csv('temp.tsv',sep='\t')
        if debug:
            print(file)
        type1=file.columns[19].split('/')[0].split('_')[0]
        type2=file.columns[21].split('/')[0].split('_')[0]
        t1=[file.columns[19],file.columns[20]]
        t2=[file.columns[21], file.columns[22]]
        #print(file.head())
        file.columns=['title','chrom','start','end','strand','peakScore','regionSize','annotation','detailed_annot','dist2TSS','promID','entrezID','nearestUnigene','nearestRefseq','nearestEnsemble','geneName','geneAlias','geneDesc','geneType','backgroundrep1TagDensity','backgroundrep2TagDensity','treatrep1TagDensity','treatrep2TagDensity','logFC','pVal','adj_pVal']
        if debug:
            print(file.head())
        file2=file[['chrom','start','end','strand','geneName','backgroundrep1TagDensity','backgroundrep2TagDensity','treatrep1TagDensity','treatrep2TagDensity','logFC','pVal','adj_pVal']]
        if debug:
            print(file2.head())
        file2['background_avgTD']=(file2['backgroundrep1TagDensity']+file2['backgroundrep2TagDensity'])/2
        file2['treat_avgTD']=(file2['treatrep1TagDensity']+file2['treatrep2TagDensity'])/2
    if revFC:
        file2['logFC']=-(file2['logFC'])
    if dge:
        if debug:
            print("Log10 TRANSFORM")
            print("BEFORE:",file2['backgroundrep1TagDensity'].values[0])
        l=[]
        for value in file2['backgroundrep1TagDensity']:
            if value>=1:
                value = np.log10(value)
                l.append(value)
            else:
                l.append(0)
        file2['log_bgrep1TD']=l
        l=[]
        for value in file2['backgroundrep2TagDensity']:
            if value>=1:
                value = np.log10(value)
                l.append(value)
            else:
                l.append(0)
        file2['log_bgrep2TD']=l
        l=[]
        for value in file2['treatrep1TagDensity']:
            if value>=1:
                value = np.log10(value)
                l.append(value)
            else:
                l.append(0)
        file2['log_trrep1TD']=l
        l=[]
        for value in file2['treatrep2TagDensity']:
            if value>=1:
                value = np.log10(value)
                l.append(value)
            else:
                l.append(0)
        file2['log_trrep2TD']=l
    lfcTest=(file2['logFC'].values[0])>0
    #print(file2['logFC'].values[0])
    #print("LFC_TEST:",lfcTest)
    type1Test=file2['background_avgTD'].values[0]
    type2Test=file2['treat_avgTD'].values[0]
    if lfcTest:
        if type1Test > type2Test:
            back=type2
            backTest=type2Test
            treat=type1
            treatTest=type1Test
            backlist=t2
            treatlist=t1
            #print("type1Test > type2Test")
            #print("TYPE1TEST:",type1Test)
            #print("TYPE2TEST:",type2Test)
            #print("BACKLIST:",backlist)
            #print("TREATLIST:",treatlist)
        else:
            back=type1
            backTest=type1Test
            treat=type2
            treatTest=type2Test
            backlist=t1
            treatlist=t2
            #print("type1Test < type2Test")
            #print("TYPE1TEST:",type1Test)
            #print("TYPE2TEST:",type2Test)
            #print("BACKLIST:",backlist)
            #print("TREATLIST:",treatlist)
    else:
        if type1Test > type2Test:
            back=type1
            backTest=type1Test
            treat=type2
            treatTest=type2Test
            backlist=t2
            treatlist=t1
            #print("type1Test > type2Test")
            #print("TYPE1TEST:",type1Test)
            #print("TYPE2TEST:",type2Test)
            #print("BACKLIST:",backlist)
            #print("TREATLIST:",treatlist)
        else:
            back=type2
            backTest=type2Test
            treat=type1
            treatTest=type1Test
            backlist=t1
            treatlist=t2
            #print("type1Test < type2Test")
            #print("TYPE1TEST:",type1Test)
            #print("TYPE2TEST:",type2Test)
            #print("BACKLIST:",backlist)
            #print("TREATLIST:",treatlist)
    backlist[0] = backlist[0].split('/')[0]
    backlist[1] = backlist[1].split('/')[0]
    treatlist[0] = treatlist[0].split('/')[0]
    treatlist[1] = treatlist[1].split('/')[0]
    if debug:
        print('\n\n')
        if lfcTest:
            print('LFC:','POSITIVE')
        else:
            print('LFC:','NEGATIVE')
        print('Background:',back)
        print('Background Mean Value:',backTest)
        print('Treat:',treat)
        print('Treat Mean Value:',treatTest)
        print('\n\n')
        print(file2)
    #print(file2.head())
    #file2.fillna('N/A', inplace=True)
    for col in file2.select_dtypes(include='object'):
        file2[col].fillna('N/A', inplace=True)
    file2.to_csv('temp2_labeled.tsv',sep='\t',header=True,index=False)
    file2.to_csv('temp2.tsv',sep='\t',header=False,index=False)
    if debug:
        print("\nFORMATTED FILE TO BE GRAPHED")
        subprocess.call("head temp2.tsv",shell=True)
        sys.stdout.write("\n")
    if region is not None and not dge:
        highlights = []
        for idx, rfile in enumerate(region):
            reg_df = pd.read_csv(rfile, sep='\t')
            reg_cut = reg_df.iloc[:, [0, 1, 2]]
            temp_region = f'temp_region_{idx+1}.tsv'
            reg_cut.to_csv(temp_region, sep='\t', header=False, index=False)
            out_intersect = f'region_intersect_{idx+1}.tsv'
            with open(out_intersect, 'w') as temp_out:
                subprocess.call(f"bedtools intersect -wo -a temp2.tsv -b {temp_region}", shell=True, stdout=temp_out)
            if os.path.exists(out_intersect):
                hdf = pd.read_csv(out_intersect, sep='\t', header=None)
                hdf.columns = ['chrom','start','end','strand','geneName',
                               'backgroundrep1TagDensity','backgroundrep2TagDensity',
                               'treatrep1TagDensity','treatrep2TagDensity',
                               'logFC','pVal','adj_pVal',
                               'background_avgTD','treat_avgTD',
                               'chrom2','start2','end2','overlap']
                highlights.append(hdf)
            else:
                highlights.append(pd.DataFrame(columns=['chrom','start','end','strand','geneName',
                                                       'backgroundrep1TagDensity','backgroundrep2TagDensity',
                                                       'treatrep1TagDensity','treatrep2TagDensity',
                                                       'logFC','pVal','adj_pVal',
                                                       'background_avgTD','treat_avgTD',
                                                       'chrom2','start2','end2','overlap']))
        if debug:
            print(f"Collected {len(highlights)} highlight DataFrames from region files.")
        return file2, highlights, back, treat
    else:
        return file2, back, treat

    #if region is not None and not dge:
    #    highlight=pd.read_csv(region[0],sep='\t')
    #    highlight_cut=highlight.iloc[:, [0,1,2]]
    #    highlight_cut.to_csv('temp3.tsv',sep='\t',header=False,index=False)
    #    if len(region) == 2:
    #        highlight_1=pd.read_csv(region[1],sep='\t')
    #        highlight_1_cut=highlight_1.iloc[:, [0,1,2]]
    #        highlight_1_cut.to_csv('temp4.tsv',sep='\t',header=False,index=False)
    #    with open('region_intersect.tsv','w') as temp:
    #        subprocess.call("bedtools intersect -wo -a temp2.tsv -b temp3.tsv",shell=True,stdout=temp)
    #    if os.path.exists('temp4.tsv'):
    #        with open('region_intersect_2.tsv','w') as temp2:
    #            subprocess.call("bedtools intersect -wo -a temp2.tsv -b temp4.tsv",shell=True,stdout=temp2)
    #    highlight2=pd.read_csv('region_intersect.tsv',sep='\t',header=None)
    #    highlight2.columns=['chrom','start','end','strand','geneName','backgroundrep1TagDensity','backgroundrep2TagDensity','treatrep1TagDensity','treatrep2TagDensity','logFC','pVal','adj_pVal','background_avgTD','treat_avgTD','chrom2','start2','end2','overlap']
    #    if os.path.exists('region_intersect_2.tsv'):
    #        highlight_2=pd.read_csv('region_intersect_2.tsv',sep='\t',header=None)
    #        highlight_2.columns=['chrom','start','end','strand','geneName','backgroundrep1TagDensity','backgroundrep2TagDensity','treatrep1TagDensity','treatrep2TagDensity','logFC','pVal','adj_pVal','background_avgTD','treat_avgTD','chrom2','start2','end2','overlap']
            #print(highlight2.head())
            #print(highlight_2.head())
    #    if debug:
    #        print("REGIONS TO BE HIGHLIGHTED")
    #        subprocess.call("head region_intersect.tsv",shell=True)
    #        if os.path.exists('region_intersect_2.tsv'):
    #            subprocess.call("head region_intersect_2.tsv",shell=True)
    #    return file2,highlight2,back,treat,highlight_2
    #else:
    #    return file2,back,treat
    

def replicateRegression(f2, treat):
    """
    Completes linear regression on the two replicate treat values. Replicate columns dictated by dge and revFC. 
    dge indicates differential gene expression file, revFC indicates treat and background are in wrong columns due to reverse order of deseq2 inputs.

    Params:
        - f2 (file): file used to complete regression
        - treat (str): treat value output by diffExpress(), for use in naming the dot-dot plot output by the function.

    Results:
        - replicate_correlation_plot.pdf (file): Scatterplot with included R-squared value for correlation test between TREAT replicates.
        - replicate_outliers.txt (file): Tab-delimited rows flagged as outliers based on regression residuals.
    """
    # Get column names from temp.tsv
    if dge:
        fName = pd.read_csv('temp.tsv', sep=',')
    else:
        fName = pd.read_csv('temp.tsv', sep='\t')
    columnNames = list(fName.columns.values)

    # Identify replicate columns
    if revFC:
        if dge:
            x_col = 'log_bgrep1TD'
            y_col = 'log_bgrep2TD'
            rep1 = columnNames[-5].split('_')[1]
            rep2 = columnNames[-4].split('_')[1]
        else:
            x_col = 'backgroundrep1TagDensity'
            y_col = 'backgroundrep2TagDensity'
            rep1 = columnNames[-7].split('/')[0]
            rep2 = columnNames[-6].split('/')[0]
    else:
        if dge:
            x_col = 'log_trrep1TD'
            y_col = 'log_trrep2TD'
            rep1 = columnNames[-7].split('_')[1]
            rep2 = columnNames[-6].split('_')[1]
        else:
            x_col = 'treatrep1TagDensity'
            y_col = 'treatrep2TagDensity'
            rep1 = columnNames[-5].split('/')[0]
            rep2 = columnNames[-4].split('/')[0]

    if debug:
        print("\nREPLICATES ACCESSED:")
        print("REPLICATE1:", rep1)
        print("REPLICATE2:", rep2, "\n")

    # Prepare x/y values for regression
    if dge:
        x_vals = f2[x_col]
        y_vals = f2[y_col]
    else:
        x_vals = 2 ** f2[x_col]
        y_vals = 2 ** f2[y_col]

    # drop invalid points
    mask_valid = (~pd.isnull(x_vals)) & (~pd.isnull(y_vals)) & np.isfinite(x_vals) & np.isfinite(y_vals)
    x_reg = x_vals[mask_valid]
    y_reg = y_vals[mask_valid]

    # linear regression
    if len(x_reg) < 2:
        if debug:
            print("Not enough valid points for regression (n < 2). Skipping.")
        slope = intercept = r_value = p_value = std_err = np.nan
        spearman_corr = spearman_p = np.nan
    else:
        slope, intercept, r_value, p_value, std_err = linregress(x_reg, y_reg)
        spearman_corr, spearman_p = spearmanr(x_reg, y_reg)

    # Outlier detection (identity line: y - x)
    residuals = y_vals - x_vals
    valid_resid = (~pd.isnull(residuals)) & np.isfinite(residuals)
    # Compute SD ONLY on VALID residuals
    resid_std = residuals[valid_resid].std()
    # Compare against FULL residual vector
    mask_outlier = valid_resid & (abs(residuals) > 3 * resid_std)

    n_out = int(mask_outlier.sum())

    # Prepare outlier dataframe with x/y values
    outliers = f2[mask_outlier].copy()
    if not outliers.empty:
        outliers['x_val'] = x_vals[mask_outlier].values
        outliers['y_val'] = y_vals[mask_outlier].values

    outlier_file = 'replicate_outliers.txt'

    # Save outliers reliably, handle existing file
    if os.path.exists(outlier_file):
        existing = pd.read_csv(outlier_file, sep='\t', dtype=str)
        has_xy = ('x_val' in existing.columns) and ('y_val' in existing.columns)
        if not outliers.empty:
            if has_xy:
                outliers.to_csv(outlier_file, sep='\t', index=False, mode='a', header=False)
            else:
                combined = pd.concat([existing, outliers], ignore_index=True, sort=False)
                cols = list(existing.columns)
                for c in ['x_val','y_val']:
                    if c in combined.columns and c not in cols:
                        cols.append(c)
                combined = combined[cols]
                combined.to_csv(outlier_file, sep='\t', index=False)
        else:
            if not has_xy:
                existing['x_val'] = np.nan
                existing['y_val'] = np.nan
                existing.to_csv(outlier_file, sep='\t', index=False)
    else:
        outliers.to_csv(outlier_file, sep='\t', index=False)

    if debug:
        print(f"Outliers found: {n_out}. Outlier file: {outlier_file}")

    # Save regression stats
    with open("linregress_stats.txt", "a") as fh:
        fh.write(f"SLOPE:\t{slope}\n")
        fh.write(f"INTERCEPT:\t{intercept}\n")
        fh.write(f"PEARSON R-VALUE:\t{r_value}\n")
        fh.write(f"PEARSON P-VALUE:\t{p_value}\n")
        fh.write(f"PEARSON STD ERR:\t{std_err}\n")
        fh.write(f"SPEARMAN CORR:\t{spearman_corr}\n")
        fh.write(f"SPEARMAN P-VALUE:\t{spearman_p}\n")

    if debug:
        sys.stdout.write('TagDensity Regression:\n')
        print('SLOPE:', slope)
        print('INTERCEPT:', intercept)
        print('PEARSON R_VALUE:', r_value)
        print('PEARSON P_VALUE:', p_value)
        print('STD_ERR:', std_err)
        print('SPEARMAN CORR:', spearman_corr)
        print('SPEARMAN P-VALUE:', spearman_p)
        print(f2)
        sys.stdout.write('\n')

    # Plot dot-dot plot showing regression line
    fig, ax = plt.subplots()
    # Single-series diagnostic (no categorical meaning); use a fixed Okabe-Ito hue
    # for palette consistency rather than the matplotlib default C0.
    plt.scatter(x_vals, y_vals, alpha=0.5 if not dge else 0.6, color=OCCUPANCY_CLASS_COLORS['bcl11a_only'])

    # Highlight outliers in red (REMOVED because outliers defined using log2 values)
    #if n_out > 0:
    #    plt.scatter(x_vals[mask_outlier], y_vals[mask_outlier],facecolors='none', edgecolors='red', s=40, linewidths=1.2, label='outliers')

    ax.axline((0, intercept), slope=slope, color='black')
    max_val = max(x_vals.max(), y_vals.max())
    padding = 0.05 * (max_val)
    ax.set_xlim(0, max_val + padding)
    ax.set_ylim(0, max_val + padding)
    plt.text(0.01, 0.99, 'R2=' + ('%.3f' % (r_value ** 2)), ha='left', va='top', transform=ax.transAxes)
    plt.text(0.01, 0.95, 'Spearman=' + ('%.3f' % spearman_corr), ha='left', va='top', transform=ax.transAxes)

    plt.xlabel('Replicate 1 Tag Density' if not dge else 'Replicate 1 log10(RNA counts)')
    plt.ylabel('Replicate 2 Tag Density' if not dge else 'Replicate 2 log10(RNA counts)')

    if title is not None:
        corr_title = title.split(':')[0]
        plt.title(corr_title + ':' + treat.upper() + '_Replicate_Correlation')
    else:
        plt.title('Tag Density Correlation')

    fig.savefig('replicate_correlation_plot.pdf', format='pdf')
    fig.savefig('replicate_correlation_plot.png', format='png')
    
    
def cleanup(bool):
    """
    Cleans up the directory, moving output files to a new directory named diffExpressAnalysis/. If a region file was provided, the additional output files created using the region file will be added to the output directory. Temporary files are deleted unless debug==True.
    
    Params:
        - bool (boolean): Whether a region file was provided or not.

    """
    print(outname)
    if os.path.exists(outname):
        subprocess.call(f"rm -r {outname}",shell=True)
    subprocess.call(f"mkdir {outname}",shell=True)
    subprocess.call(f"mv *.pdf {outname}/",shell=True)
    subprocess.call(f"mv *.png {outname}",shell=True)
    subprocess.call(f"mv down_regulated.tsv {outname}/",shell=True)
    subprocess.call(f"mv up_regulated.tsv {outname}/",shell=True)
    subprocess.call(f"mv replicate_outliers.txt {outname}",shell=True)
    if os.path.exists("linregress_stats.txt"):
        subprocess.call(f"mv linregress_stats.txt {outname}/",shell=True)
    if bool:
        subprocess.call(f"mv up_highlighted* {outname}/",shell=True)
        subprocess.call(f"mv down_highlighted* {outname}/",shell=True)
        subprocess.call(f"mv region_intersect*.tsv {outname}/",shell=True)
    if not debug:
        subprocess.call("rm temp*",shell=True)
        subprocess.call("rm -f hbg_promoters.bed",shell=True)
    #sys.stdout.write("FINISHED.\n")
        
CANONICAL_CHROM_RE = r'^chr([1-9][0-9]?|X|Y)$'   # chr1-22, chrX, chrY only


def _build_stringent_subdir(do_contig, do_center, a_floor):
    """Name the output subdir after the operations actually applied, so the native run and
    each scrutinized re-run coexist and the directory name records what was done."""
    parts = []
    if do_contig:
        parts.append('contig')
    if do_center:
        parts.append('center')
    if a_floor is not None:
        parts.append('aFloor{0:g}'.format(a_floor))
    return 'stringent_' + '_'.join(parts) if parts else 'stringent'


def _print_ma_inspection_note():
    """Printed at the end of EVERY run: tells the user to inspect the native MA plot and
    which opt-in flag addresses what they see. With no spike-in in these lines, centering is
    an interpretation move (relative redistribution only), not a correction."""
    sys.stdout.write(
        "\n" + "-" * 64 + "\n"
        "Inspect MA_plot.png before trusting the up/down calls:\n"
        "  * bulk sitting OFF the M=0 line  -> norm2total-style global offset.\n"
        "      Re-run with --center to call redistribution RELATIVE to the bulk.\n"
        "      No spike-in here, so this is the defensible ceiling: relative\n"
        "      redistribution only, never absolute gain/loss.\n"
        "  * diagonal count 'rays' at low A -> low-coverage junk.\n"
        "      Re-run with --aFloor N   (N = the A where the rays end, ~3).\n"
        "  * --canonicalContigs drops non-canonical contigs (recommended for any\n"
        "      thesis-grade call set).\n"
        "Any of these flags writes a stringent_* subdir alongside these native outputs;\n"
        "the native (uncentered, unfiltered) plot is kept as the evidence that the\n"
        "interpretation was warranted.\n"
        + "-" * 64 + "\n")


def stringentLayer(file2, do_contig=False, do_center=False, a_floor=None,
                   lfc_thresh=1.0, fdr_thresh=0.05, use_p=False, outdir=None,
                   highlights=None, label_genes=None):
    """
    Opt-in re-analysis layer. Additive: does NOT modify any base output, writes only into
    outdir, and is wrapped by the caller so any failure leaves the native run untouched.
    Each operation is INDEPENDENTLY gated -- nothing here runs unless its flag is set:

      do_contig  (--canonicalContigs) : keep chr1-22/chrX/chrY; drop *_hap*/*_random/
                                        chrUn_*/*_gl* (peak data only).
      do_center  (--center)           : median-center M on well-covered peaks to call
                                        redistribution RELATIVE to the bulk. This is an
                                        INTERPRETATION move for an off-center bulk with no
                                        spike-in, not a correction: it discards the global
                                        component (artifact or real -- indistinguishable
                                        without spike-in) and keeps only relative movement.
      a_floor    (--aFloor N)         : drop peaks with A < N (low-coverage junk) and
                                        restrict the centering median to A >= N.

    Calling: (padj < fdr_thresh) & (|M_call| >= lfc_thresh) [& A >= a_floor if set],
    where M_call = M - median(M | A>=floor) if centered, else raw M.

    Outputs (mirror the base filenames inside outdir, plus a counts panel + summary):
      up/down_regulated.tsv           : base column contract; 'logFC' holds M_call.
      up/down_regulated.annotated.tsv : companion with raw logFC + A, M_center, M_call.
      base_volcanoPlot / MA_plot       : on M_call; A-floor drawn if set.
      full_volcanoPlot                 : base_volcanoPlot + -r overlays + --labelSpecific labels.
      counts_at_hits                   : per-replicate log2 tag densities at top hits.
      stringent_summary.txt            : ops applied + parameters + counts.
    """
    os.makedirs(outdir, exist_ok=True)
    pcol = 'pVal' if use_p else 'adj_pVal'

    df = file2.copy()

    # 1. canonical-contig filter (gated; peak data only)
    n_total = len(df)
    n_dropped = 0
    if do_contig and 'chrom' in df.columns:
        keep = df['chrom'].astype(str).str.match(CANONICAL_CHROM_RE)
        n_dropped = int((~keep).sum())
        df = df[keep].copy()

    # numeric guards
    for c in ['logFC', pcol, 'background_avgTD', 'treat_avgTD',
              'backgroundrep1TagDensity', 'backgroundrep2TagDensity',
              'treatrep1TagDensity', 'treatrep2TagDensity']:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors='coerce')

    # 2. A, M, and gated median-centering
    df['A'] = (df['background_avgTD'] + df['treat_avgTD']) / 2.0
    df['M'] = df['logFC']
    if do_center:
        wellcov = df[df['A'] >= a_floor] if a_floor is not None else df
        m_center = float(np.nanmedian(wellcov['M'])) if len(wellcov) else 0.0
        if len(wellcov) < 50:
            print("WARNING (stringent layer): only {0} peaks in the centering set; "
                  "median offset estimate may be unstable.".format(len(wellcov)))
    else:
        m_center = 0.0
    df['M_center'] = m_center
    df['M_call'] = df['M'] - m_center

    # 3. calling: significance, effect on M_call, and (if set) coverage
    valid = df[pcol].notna() & df['M_call'].notna() & df['A'].notna()
    sig = df[pcol] < fdr_thresh
    passA = (df['A'] >= a_floor) if a_floor is not None else True
    up   = df[valid & sig & passA & (df['M_call'] >=  lfc_thresh)].copy()
    down = df[valid & sig & passA & (df['M_call'] <= -lfc_thresh)].copy()

    # ---- peaksets: preserve base column contract; 'logFC' holds M_call ----
    export_cols = list(file2.columns)
    annot_extra = [c for c in ['A', 'M_center', 'M_call'] if c not in export_cols]
    def _write_peakset(sub, contract_name, annot_name):
        contract = sub.copy()
        contract['logFC'] = contract['M_call']
        contract[export_cols].to_csv(os.path.join(outdir, contract_name), sep='\t', index=False)
        sub[export_cols + annot_extra].to_csv(os.path.join(outdir, annot_name), sep='\t', index=False)
    _write_peakset(up,   'up_regulated.tsv',   'up_regulated.annotated.tsv')
    _write_peakset(down, 'down_regulated.tsv', 'down_regulated.annotated.tsv')

    xlab_fc = 'M_call (centered logFC)' if do_center else 'M (logFC)'

    # ---- volcano on M_call ----
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(df['M_call'], -np.log10(df[pcol].clip(lower=1e-300)), s=1, color=DIRECTION_COLORS['ns'], label='Not significant')
    ax.scatter(down['M_call'], -np.log10(down[pcol].clip(lower=1e-300)), s=3, color=DIRECTION_COLORS['decreased'], label='Down-regulated')
    ax.scatter(up['M_call'],   -np.log10(up[pcol].clip(lower=1e-300)),   s=3, color=DIRECTION_COLORS['increased'],  label='Up-regulated')
    ax.axvline(-lfc_thresh, color=_THRESHOLD_COLOR, linestyle='--', alpha=0.9, zorder=_THRESHOLD_ZORDER)
    ax.axvline( lfc_thresh, color=_THRESHOLD_COLOR, linestyle='--', alpha=0.9, zorder=_THRESHOLD_ZORDER)
    ax.axhline(-np.log10(fdr_thresh), color=_THRESHOLD_COLOR, linestyle='--', alpha=0.9, zorder=_THRESHOLD_ZORDER)
    ax.set_xlabel(xlab_fc)
    ax.set_ylabel('-log(p-val)' if use_p else '-logFDR')
    ax.legend(fontsize=8)
    ttl = 'Volcano'
    if do_center:
        ttl += ' (centered; offset removed = {0:+.3f})'.format(m_center)
    ax.set_title(ttl)
    fig.savefig(os.path.join(outdir, 'base_volcanoPlot.pdf'), format='pdf')
    fig.savefig(os.path.join(outdir, 'base_volcanoPlot.png'), format='png')

    # ---- full volcano: same plot + -r overlays + --labelSpecific labels (if given) ----
    # Isolated so a labeling problem cannot cost the MA / counts / summary outputs below.
    try:
        if highlights:
            for hset, name, (color, marker) in zip(highlights, [tName1, tName2, tName3], HIGHLIGHT_STYLES):
                if hset is None or hset.empty:
                    continue
                h = hset[hset['chrom'].astype(str).str.match(CANONICAL_CHROM_RE)] if do_contig else hset
                hx = pd.to_numeric(h['logFC'], errors='coerce') - m_center
                hy = -np.log10(pd.to_numeric(h[pcol], errors='coerce').clip(lower=1e-300))
                ax.scatter(hx, hy, s=16, label=name, color=color, marker=marker,
                           edgecolors=_HIGHLIGHT_EDGE, linewidths=0.4)
        texts = []
        for g in (label_genes or []):
            rows = df[df['geneName'].astype(str) == g] if 'geneName' in df.columns else df.iloc[0:0]
            rows = rows[rows['M_call'].notna() & rows[pcol].notna()]
            if prom and len(rows):
                rows = rows[np.array([bool(ensureOneLabel(r, promWindow)) for _, r in rows.iterrows()])]
            if rows.empty:
                print("NOTE (stringent layer): no {0} peak to label in the stringent set{1}.".format(
                    g, " (promoter-only)" if prom else ""))
                continue
            ry = -np.log10(rows[pcol].clip(lower=1e-300))
            ax.scatter(rows['M_call'], ry, s=4, color='black')
            for xv, yv in zip(rows['M_call'], ry):
                texts.append(ax.text(xv, yv, g, fontsize=_LABEL_FONTSIZE, fontweight='bold'))
        _disperse_labels(texts, ax=ax)
        ax.legend(fontsize=8)
        fig.savefig(os.path.join(outdir, 'full_volcanoPlot.pdf'), format='pdf')
        fig.savefig(os.path.join(outdir, 'full_volcanoPlot.png'), format='png')
    except Exception as _e:
        print("WARNING (stringent layer): full_volcanoPlot not written ({0}).".format(_e))
    plt.close(fig)

    # ---- MA on M_call: three render states when a floor is active ----
    fig, ax = plt.subplots(figsize=(6, 6))
    called_idx = up.index.union(down.index)
    if a_floor is not None:
        excl   = df[df['A'] < a_floor]
        ret    = df[df['A'] >= a_floor]
        ns_ret = ret[~ret.index.isin(called_idx)]
        # Excluded points would collide with the ns grey if also filled grey; render
        # them hollow so fill (not a near-identical shade) carries the distinction.
        ax.scatter(excl['A'], excl['M_call'], s=6, alpha=0.4, facecolors='none',
                   edgecolors='#999999', linewidths=0.4,
                   label='A < floor: excluded (n={0})'.format(len(excl)))
        ax.scatter(ns_ret['A'], ns_ret['M_call'], s=10, alpha=0.7, color=DIRECTION_COLORS['ns'], label='Not significant')
    else:
        ns_ret = df[~df.index.isin(called_idx)]
        ax.scatter(ns_ret['A'], ns_ret['M_call'], s=10, alpha=0.7, color=DIRECTION_COLORS['ns'], label='Not significant')
    ax.scatter(up['A'],   up['M_call'],   s=10, color=DIRECTION_COLORS['increased'],  label='Up-regulated')
    ax.scatter(down['A'], down['M_call'], s=10, color=DIRECTION_COLORS['decreased'], label='Down-regulated')
    ax.axhline(0, linestyle='--', linewidth=1, color='black')
    if len(df):
        mmax = float(np.nanmax(np.abs(df['M_call'])))
        ax.set_ylim(-mmax, mmax)
        if a_floor is not None:
            xl = ax.get_xlim()
            ax.axvspan(xl[0], a_floor, color='grey', alpha=0.08, zorder=0)  # shaded 'removed' region
            ax.set_xlim(xl)
            ax.axvline(a_floor, linestyle=':', linewidth=1.2, color='#555555')
            ax.text(a_floor, mmax, ' A-floor={0:g}'.format(a_floor), color='#555555', va='top', fontsize=7)
    ax.set_xlabel('A (mean log2 tag density)')
    ax.set_ylabel(xlab_fc)
    ax.set_title('MA Plot' + (' (centered)' if do_center else ''))
    ax.legend(fontsize=7, loc='upper right')
    fig.savefig(os.path.join(outdir, 'MA_plot.pdf'), format='pdf')
    fig.savefig(os.path.join(outdir, 'MA_plot.png'), format='png')
    plt.close(fig)

    # ---- counts-at-hits ----
    rep_cols = ['backgroundrep1TagDensity', 'backgroundrep2TagDensity',
                'treatrep1TagDensity', 'treatrep2TagDensity']
    if all(c in df.columns for c in rep_cols):
        topn = 15
        up_top   = up.reindex(up['M_call'].sort_values(ascending=False).index).head(topn)
        down_top = down.reindex(down['M_call'].sort_values(ascending=True).index).head(topn)
        hits = pd.concat([up_top, down_top])
        if len(hits):
            mat = hits[rep_cols].to_numpy(dtype=float)
            labels = []
            for _, r in hits.iterrows():
                nm = ''
                if 'geneName' in hits.columns:
                    g = str(r['geneName'])
                    if g not in ('N/A', 'nan', ''):
                        nm = g
                if not nm:
                    nm = "{0}:{1}".format(r['chrom'], r['start']) if 'chrom' in hits.columns else 'NA'
                labels.append(nm)
            fig, ax = plt.subplots(figsize=(5, max(3, 0.28 * len(hits))))
            im = ax.imshow(mat, aspect='auto', cmap='viridis')
            ax.set_xticks(range(4))
            ax.set_xticklabels(['bg rep1', 'bg rep2', 'treat rep1', 'treat rep2'],
                               rotation=30, ha='right', fontsize=7)
            ax.set_yticks(range(len(labels)))
            ax.set_yticklabels(labels, fontsize=5)
            if len(up_top):
                ax.axhline(len(up_top) - 0.5, color='white', lw=1.2)
            ax.set_title('Counts at top hits (log2 tag density)', fontsize=9)
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
            fig.tight_layout()
            fig.savefig(os.path.join(outdir, 'counts_at_hits.pdf'), format='pdf')
            fig.savefig(os.path.join(outdir, 'counts_at_hits.png'), format='png')
            plt.close(fig)

    # ---- provenance ----
    with open(os.path.join(outdir, 'stringent_summary.txt'), 'w') as fh:
        fh.write("stringent re-analysis layer\n")
        fh.write("canonical_contig_filter\t{0}\n".format(do_contig))
        fh.write("centering\t{0}\n".format(do_center))
        fh.write("a_floor\t{0}\n".format(a_floor))
        fh.write("significance_col\t{0}\n".format(pcol))
        fh.write("fdr_thresh\t{0}\n".format(fdr_thresh))
        fh.write("lfc_thresh(|M_call|)\t{0}\n".format(lfc_thresh))
        fh.write("m_center(offset_removed)\t{0}\n".format(m_center))
        fh.write("n_total_input\t{0}\n".format(n_total))
        fh.write("n_dropped_noncanonical\t{0}\n".format(n_dropped))
        fh.write("n_rows_analyzed\t{0}\n".format(len(df)))
        fh.write("n_up\t{0}\n".format(len(up)))
        fh.write("n_down\t{0}\n".format(len(down)))
        fh.write("NOTE: up/down_regulated.tsv preserve the base column contract; 'logFC' holds "
                 "M_call (centered if --center, else raw). Raw logFC is in the .annotated.tsv companions.\n")

    # ---- stdout: report exactly what was applied ----
    applied = []
    if do_contig:
        applied.append('canonical-contig filter')
    if do_center:
        applied.append('centering (offset removed={0:+.3f})'.format(m_center))
    if a_floor is not None:
        applied.append('A-floor={0:g}'.format(a_floor))
    sys.stdout.write("\n[stringent re-analysis] applied: " + "; ".join(applied) + "\n")
    if do_contig:
        sys.stdout.write("  non-canonical contigs dropped: {0}\n".format(n_dropped))
    cond = "|M{0}|>={1}, padj<{2}".format('_call' if do_center else '', lfc_thresh, fdr_thresh)
    if a_floor is not None:
        cond += ", A>={0:g}".format(a_floor)
    sys.stdout.write("  calls: up={0}  down={1}   ({2})\n".format(len(up), len(down), cond))
    sys.stdout.write("  outputs: {0}\n".format(outdir))


#execution
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('-f','--file',help='deseq2 result file',required=True)
    parser.add_argument('-r','--regions',help='Optional BED file of regions of interest. Takes up to three files, separated by a space. If using multiple volcano plots with the same files, enter files in the same order to maintain consistent color mapping', nargs='*', required=False, default=None)
    parser.add_argument('--reverseFC',help= 'use to swap which group is used as background. Run once to see which group is used as background! Alternatively, manually open file to determine which is background. This flag will also reverse columns used for replicate correlation regression',action='store_true')
    parser.add_argument('-p','--usePvalue',help='enable to use p value in volcano plot instead of FDR. Not recommended unless only 1 replicate used for DESEQ2. Note that difinitive conclusions CANNOT be derived from these results!',action='store_true')
    parser.add_argument('-lt','--lfcThresh',help='threshhold to define significant LogFC. Default=2',required=False, default=2)
    parser.add_argument('-pt','--pThresh',help='threshold to define either p value or FDR as significant. Note will use FDR by default unless -p flag used. Defualt=0.01',required=False, default=0.01)
    parser.add_argument('-t','--title',help='plot title. Use ":" to separate anaylysis type and groups. Anything placed before ":" will be included on both graphs',required=False)
    parser.add_argument('--labelVolcano',help='automatically add gene labels to volcano plot.',action='store_true')
    parser.add_argument('--numberLabels',help='Number of labels for each up- and down-regulated gene. Use with --labelVolcano. Default=10',default=10,required=False)
    parser.add_argument('--labelSpecific', help='list of specific genes to highlight (i.e. --labelSpecific HBG1 HBG2 HBB HBZ). The gene(s) will be labeled and the size of the dot will be increased.', nargs='*', required=False)
    parser.add_argument('--labelPromoterOnly',help='use flag to only mark promoter regions when labeling with --labelSpecific. Not compatable with dge output data.',action='store_true')
    parser.add_argument('--onlyOneLabel',help='use flag to emit at most one label per gene when labeling with --labelSpecific, keeping the most significant entry. Useful for peak-level input where one gene can carry several differential peaks.',action='store_true')
    parser.add_argument('--promoterWindow',help='If using --labelPromoterOnly, You can optionally determine the length of the promoter window to use. Default=2000, options: [1000, 2000, 5000].',default=2000)
    parser.add_argument('--overrideHBG',help='use to enable override of labeling where DESEQ output region intersects with HBG1/HBG2. When enabled, if HBG1 and/or HBG2 are present in --labelSpecific input, the respective HBG gene promoter is labeled if not present in homer annotations, but intersects a region within the DESEQ2 output. Due to the merge step prior to DESEQ2, it is possible that HBG1/2 promoters are obfuscated during homer annotation. Only works when --dge NOT used AND labelSpecific includes HBG1 and/or HBG2.', action='store_true', default=False)
    parser.add_argument('--dge',help='use flag if using differential gene expression analysis output; please be sure the sample column headers are in the form X_<condition>.<conditionID> where X is any character or string.',action='store_true',default=False)
    parser.add_argument('--debug',help='not for end user',action='store_true',default=False)
    parser.add_argument('--canonicalContigs',help='Stringent re-analysis (opt-in): restrict to canonical contigs (chr1-22, chrX, chrY); drop *_hap*/*_random/chrUn_*/*_gl*.',action='store_true',default=False)
    parser.add_argument('--center',help='Stringent re-analysis (opt-in): median-center M to call redistribution RELATIVE to the bulk when the MA bulk is off-center and there is no spike-in. Interpretation move, not a correction -- discards the global component.',action='store_true',default=False)
    parser.add_argument('--aFloor',help='Stringent re-analysis (opt-in): A (mean log2 tag density) floor. Drops low-coverage peaks (read off the MA where the low-A rays end, ~3) and restricts the --center median. Omit for no floor.',default=None,type=float)
    args=parser.parse_args()
    
    file1 = args.file
    global outname
    outname_init = file1.split('.')[0]   # KEEP THIS
    outname = os.path.join(os.path.dirname(os.path.abspath(file1)), outname_init)
    reg = args.regions
    #print(reg)
    if reg is not None:
        global tName1, tName2, tName3
        tName1 = os.path.splitext(os.path.basename(reg[0]))[0].split('.')[0]
        tName2 = None
        tName3 = None
        if len(reg) >= 2:
            tName2 = os.path.splitext(os.path.basename(reg[1]))[0].split('.')[0]
            if '/' in tName2:
                tName2 = tName2.split('-')[0]
        if len(reg) >= 3:
            tName3 = os.path.splitext(os.path.basename(reg[2]))[0].split('.')[0]
            if '/' in tName3:
                tName3 = tName3.split('-')[0]
    #if reg is not None:
    #    global tName1
    #    tName1=os.path.splitext(os.path.basename(reg[0]))[0]
    #    tName1=tName1.split('.')[0]
    #    if len(reg) == 2:
    #        global tName2
    #        tName2 = os.path.splitext(os.path.basename(reg[1]))[0]
    #        if '/' in tName2:
    #            tName2 = tName2.split('-')[0]
    #    if len(reg) == 3:
    #        global tName3
    #        tName3 = os.path.splitext(os.path.basename(reg[2]))[0]
    #        if '/' in tName3:
    #            tName3 = tName3.split('-')[0]
    global revFC
    revFC = args.reverseFC
    global p
    p = args.usePvalue
    global lfc_thresh
    lfc_thresh = float(args.lfcThresh)
    global fdr_thresh
    fdr_thresh = float(args.pThresh)
    global title
    title = args.title
    global lab
    lab = args.labelVolcano
    global labNum
    labNum = int(args.numberLabels)
    global dge
    dge = args.dge
    global spec
    spec = args.labelSpecific
    global prom
    prom = args.labelPromoterOnly
    global onlyOne
    onlyOne = args.onlyOneLabel
    global promWindow
    try:
        promWindow = int(args.promoterWindow)
        if promWindow not in [1000, 2000, 5000]:
            raise ValueError
    except (ValueError, TypeError):
        print("Promoter Window must be 1000, 2000, or 5000")
        sys.exit(1)
    global override
    override = args.overrideHBG
    global debug
    debug = args.debug
    global aFloor
    aFloor = float(args.aFloor) if args.aFloor is not None else None
    global do_center
    do_center = args.center
    global do_contig
    do_contig = args.canonicalContigs
    global path
    path = os.getcwd()
    if not debug:
        if reg is not None:
            cleanupBool=True
        else:
            cleanupBool=False
    if debug:
        sys.stdout.write('\nINPUT FILES:\n')
        sys.stdout.write('FILE: '+file1+'\n')
        sys.stdout.write('OUTNAME: '+outname+'\n')
        if reg is not None:
            sys.stdout.write('REGION FILES: '+reg[0]+'\t'+reg[1]+'\n')
        else:
            sys.stdout.write('REGION FILE: NONE\n')
        sys.stdout.write('FILE PATH: '+path+'\n\n')
    if reg is not None and dge == False:
        file2, highlights, back, treat = diffExpress(file1, reg)
        plotVolcano(file2, labNum, highlight=highlights)
    #if reg is not None and dge==False:
    #    if len(reg) == 2:
    #        file2,highlight,back,treat,highlight_=diffExpress(file1,reg)
    #        plotVolcano(file2,labNum,highlight=[highlight,highlight_])
    #    else:
    #        file2,highlight,back,treat,highlight_=diffExpress(file1,reg)
    #        plotVolcano(file2,labNum,highlight=highlight)
    else:
        file2,back,treat=diffExpress(file1)
        if debug:
            print(file2.head())
        plotVolcano(file2,labNum)
    if revFC and p:
        plotMA(file2,background_col='treat_avgTD',treat_col='background_avgTD',padj_col='pVal')
    elif revFC:
        plotMA(file2,background_col='treat_avgTD',treat_col='background_avgTD')
    elif p:
        plotMA(file2,padj_col='pVal')
    else:
        plotMA(file2)
    if not file1.split('/')[-1].startswith('test'):
        replicateRegression(file2, treat)
    else:
        print("\nNOTE: TEST DATAFRAME USED!")
    if not debug:
        cleanup(cleanupBool)
    # ---- stringent re-analysis layer (opt-in; each op individually gated) ----
    run_stringent = do_contig or do_center or (aFloor is not None)
    if run_stringent:
        try:
            _outsub = os.path.join(outname, _build_stringent_subdir(do_contig, do_center, aFloor))
            stringentLayer(file2, do_contig=do_contig, do_center=do_center, a_floor=aFloor,
                           lfc_thresh=lfc_thresh, fdr_thresh=fdr_thresh, use_p=p, outdir=_outsub,
                           highlights=highlights if (reg is not None and not dge) else None,
                           label_genes=spec)
        except Exception as _e:
            print("WARNING: stringent layer failed ({0}); native outputs are unaffected.".format(_e))
    if dge:
        print("\nOutputs files located in:    {0}".format(outname))
        print("BACKGROUND:    {0}".format(back))
        print("TREAT:   {0}".format(treat))
        print("Note that replicate correlation uses the TREAT group")
        print("Note that the volcano plot has been plotted so that the TREAT group is marked up- or down-regulated compared to BACKGROUND group. Re-run using --reverseFC flag to swap groups.\n")
        
    else: ##NOTE: TEMPORARY FIX. FIND THE ISSUE.
        print("\nOutputs files located in:    {0}".format(outname))
        print("BACKGROUND:    {0}".format(back))
        print("TREAT:   {0}".format(treat))
        print("Note that replicate correlation uses the TREAT group")
        print("Note that the volcano plot has been plotted so that the TREAT group is marked up- or down-regulated compared to BACKGROUND group. Re-run using --reverseFC flag to swap groups.\n")
    _print_ma_inspection_note()

if __name__=="__main__":
    warnings.filterwarnings("ignore")
    main()
