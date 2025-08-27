#! /bin/python3

"""*******************************************************************************
    Name: INVPG-annot
    Description: INVPG-annot aims to annotate inversions among bubbles extracted from a pangenome graph.
    Authors: Sandra Romain, Siegfried Dubois
    Contact: claire.lemaitre@inria.fr, Inria/Univ Rennes/GenScale, Campus de Beaulieu, 35042 Rennes Cedex, France
    
    Copyright (C) 2024 Inria
    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU Affero General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.
    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
    GNU Affero General Public License for more details.
    You should have received a copy of the GNU Affero General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.
*******************************************************************************"""

from typing import Any
from os import path
from pathlib import Path
import pysam


def allele_lengths(
    alleles: list[str],
    info: pysam.VariantRecordInfo
):
    """Extracts reference and alternative allele lengths from VCF record.

    Parameters
    ----------
    alleles: list[str]
        list of alleles from VCF record
    info : pysam.VariantRecordInfo
        INFO field of VCF record

    Returns
    -------
    list[int]
        List of reference allele length (element 0) and alternative allele length(s) (elements after 0)
    """

    if "ALEN" in info:
        return [int(alen) for alen in info["ALEN"]]

    else:
        return [len(allele) for allele in alleles]


def is_balanced(
    ref_len: int,
    alt_len: int,
    div: int,
) -> bool:
    """Analyses if the inversion is balanced or not

    Parameters
    ----------
    ref_len : int
        length on the reference path
    alt_len : int
        length on the alternate path

    Returns
    -------
    bool
        if the inversion is balanced
    """
    max_a: int = max(ref_len, alt_len)
    min_a: int = min(ref_len, alt_len)

    return max_a - min_a <= (div * max_a)


def variant_filter(
    in_vcf: str,
    div_pct: int,
    output_prefix: str,
    timestamp: str,
    threads: int,
) -> str:
    """Selects bubbles corresponding to putative balanced SVs.

    Parameters
    ----------
    in_vcf : str
        input VCF path to file
    div_pct : int
        Originally intended as the estimated percentage of genome divergence. This parameter controls the leniency of the algorithm towards allele size difference (in nt) in the first step of variant/bubble filtering.
    output_prefix: str
        Prefix for the intermediate/output files produced by this step
    timestamp: str
        Timestamp to use for the intermediate file directory
    threads: int
        Number of threads to use for VCF compression/decompression

    Returns
    -------
    str
        Path to the balanced SV VCF file.
    """
    count_input_entries: int = 0
    count_BL_entries: int = 0
    div: float = float(div_pct) / 100
    min_len: int = 50
    f_INFO: int = 7

    # Managing output folders
    if '/' not in output_prefix:
        output_folder = './'
    else:
        output_folder = '/'.join(
            [x for x in output_prefix.split('/')][:-1]
        ) + '/'
    Path(output_folder).mkdir(parents=True, exist_ok=True)

    temp_folder = f"{output_folder}res_{timestamp}/"
    Path(temp_folder).mkdir(parents=True, exist_ok=True)

    output_stats = output_prefix.replace(".bed", "") + ".stats"

    in_vcf = pysam.VariantFile(in_vcf, 'r', threads=threads)

    out_vcf_header = in_vcf.header.copy()
    BL_header_kv_pairs = [("ID", "BL"), ("Number", "."), ("Type", "Integer"), ("Description", "0-based allele indices for candidate balanced alleles relative to REF")]
    out_vcf_header.add_meta(key="INFO", items=BL_header_kv_pairs)

    outVCF = f"{temp_folder}balanced_svs.vcf"
    out_vcf_balanced = pysam.VariantFile(outVCF, 'w', header=out_vcf_header, threads=threads)

    for vcf_record in in_vcf.fetch():
        count_input_entries += 1
        allele_lens = allele_lengths(list(vcf_record.alleles), vcf_record.info)
        if all([allele_len < min_len for allele_len in allele_lens]):
            continue

        i_bal: list[int] = list()

        for i_alt in range(len(allele_lens)-1):
            if is_balanced(ref_len=allele_lens[0], alt_len=allele_lens[i_alt+1], div=div):
                i_bal.append(i_alt + 1)

        # ---------------------------------------------------
        # Output balanced SV
        # ---------------------------------------------------
        if len(i_bal) > 0:
            out_vcf_record = vcf_record.copy()
            out_vcf_record.translate(out_vcf_header)
            out_vcf_record.info["BL"] = i_bal

            out_vcf_balanced.write(out_vcf_record)

            count_BL_entries += 1
#    with open(outVCF := f"{temp_folder}balanced_svs.vcf", 'w', encoding='utf-8') as out_vcf_balanced:
#        with open(in_vcf, 'r', encoding='utf-8') as file:
#            for line in file:

#                if line.startswith("#"):
#                    out_vcf_balanced.write(line)
#                    continue

#                count_input_entries += 1
#                parsed_line: dict[str, Any] = parse_vcf_line(line)

#                if parsed_line["ref_len"] < min_len and all([alt < min_len for alt in parsed_line["alt_len"]]):
#                    continue

#                i_bal: list[str] = list()

#                for i_alt in range(len(parsed_line["alt_len"])):

#                    alt_len: int = parsed_line["alt_len"][i_alt]

#                    if is_balanced(
#                        ref_len=parsed_line["ref_len"],
#                        alt_len=alt_len,
#                        div=div,
#                    ):
#                        i_bal.append(str(i_alt + 1))

#                # ---------------------------------------------------
#                # Output balanced SV
#                # ---------------------------------------------------
#                if len(i_bal) > 0:

#                    vcf_array: list[str] = line.rstrip().split("\t")

#                    bal_INFO: str = f"BL={','.join(i_bal)}"
#                    new_INFO: str = ";".join([vcf_array[7], bal_INFO])

#                    vcf_array[f_INFO] = new_INFO
#                    out_vcf_balanced.write("\t".join(vcf_array)+"\n")

#                    count_BL_entries += 1

    in_vcf.close()
    out_vcf_balanced.close()
    print(f"Bubbles after filtering: {str(count_BL_entries)}")
    with open(output_stats, "w") as stats:
        stats.write("\t".join(["Total_bubbles", str(count_input_entries)]) + "\n")
        stats.write("\t".join(["Large_bubbles", str(count_BL_entries)]) + "\n")

    return outVCF
