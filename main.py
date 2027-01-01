
from BioForge.codon_map import CODON_MAP
from BioForge.weight import AMINO_ACID_WEIGHTS

def Parser_Validator (FASTA): 

    if type(FASTA) == str and len(FASTA) != 0 and FASTA.startswith(">"):
        lines = FASTA.splitlines()
        if len(lines) >= 2:
            sequence_lines = lines[1:]
            for sequence_line in sequence_lines:
                if sequence_line.startswith(">"):
                    return None
            sequence = ''.join(sequence_lines)
            sequence = sequence.upper()
            clean_sequence = str()
            for character in sequence:
                if character in 'ATGC':
                    clean_sequence += character
            if len(clean_sequence) == 0:
                return None       
        else:
            return None
        
        id = lines[0][1:].strip()
        if len(id) == 0:
            return None
        
        input_dict = {}
        input_dict['id'] = id
        input_dict['sequence'] = clean_sequence
        return input_dict
        
    else:
        return None

def strand_maker(sequence):
    complements = {'A':'T', 'T':'A', 'C':'G', 'G':'C'}
    complement_list = []
    for character in sequence:
        complement_list.append(complements[character])
    complement = ''.join(complement_list)
    reverse_complement = complement[::-1]
    return {'forward':sequence, 'reverse_complement': reverse_complement}


def finding_ORFs(strands, codon_map):
    ORFs_list = []
    for strand in ['forward', 'reverse_complement']:
        sequence = strands[strand]
        DNAtoRNA_Changer = {'T': 'U', 'A':'A', 'C':'C', 'G': 'G'}
        RNAstrand_list = []
        for character in sequence:
            RNAstrand_list.append(DNAtoRNA_Changer[character])
        RNAstrand = ''.join(RNAstrand_list)
        for i in range(0,3):
            orf_in_progress = False
            position = i  
            while len(RNAstrand[position:]) >= 3:
                codon = RNAstrand[position:position + 3]
                if orf_in_progress:
                    if codon in ['UAA', 'UAG', 'UGA']:
                        ORFs_list.append({'sequence': protein, 'strand': strand, 'start_pos': starting_position})
                        orf_in_progress = False
                    else:
                        protein += codon_map[codon]
                        
                
                else:
                    if codon == 'AUG':
                        orf_in_progress = True
                        protein = 'M'
                        starting_position = position
                position += 3
    return ORFs_list


def length_weight_calculator(ORFs_list):
    for orf in ORFs_list:
        protein = orf['sequence']
        length = len(protein)
        orf['length'] = length
        total_weight = 0
        for amino_acid in protein:
            total_weight += AMINO_ACID_WEIGHTS[amino_acid]
        water_weight = (length - 1) * 18.015
        protein_weight = total_weight - water_weight
        orf['mw'] = protein_weight
    return ORFs_list

def filtering_accepted_protein(ORFs_list):
    accepted_proteins = []
    for orf in ORFs_list:
        protein_id= 'BFG_'+ (str(len(accepted_proteins) + 1).zfill(3))
        if orf['length'] >= 4 and orf['mw'] >= 500 and orf['mw'] <= 20000:
            accepted_proteins.append(orf)
            orf['protein_id'] = protein_id
    return accepted_proteins

def report_generator(accepted_proteins):
    def get_weight(protein):
        return protein['mw']
    if len(accepted_proteins) == 0:
        message = 'No valid proteins found.'
        return message
    else:
        sorted_proteins = sorted(accepted_proteins, key=get_weight, reverse=True)
        report = '======= BioForge Analysis Report =======\nID | Length | MW (kDa) | Strand'
        for protein in sorted_proteins:
            report += '\n' + protein['protein_id'] + ' | ' + str(protein['length']) + ' | ' + format(protein['mw'] / 1000, '.2f') + ' | ' + protein['strand']
        return report


FASTA = ">sample"
result = Parser_Validator(FASTA)
if result is None:
    print('Invalid FASTA input.')
else:
    result_strand_maker = strand_maker(result['sequence'])
    result_orfs = finding_ORFs(result_strand_maker, CODON_MAP)
    weighted_orfs = length_weight_calculator(result_orfs)
    filtered_proteins = filtering_accepted_protein(weighted_orfs)
    report = report_generator(filtered_proteins)
    print(report)