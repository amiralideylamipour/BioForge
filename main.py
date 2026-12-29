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

#print(Parser_Validator(">test_len_4 | a protein of length 5\nagct NNN ATGAAA GCATTTGGGTAG GTC")) 

def strand_maker(sequence):
    complements = {'A':'T', 'T':'A', 'C':'G', 'G':'C'}
    complement_list = []
    for character in sequence:
        complement_list.append(complements[character])
    complement = ''.join(complement_list)
    reverse_complement = complement[::-1]
    return {'forward':sequence, 'reverse_complement': reverse_complement}

#print(strand_maker('AGCTATGAAAGCATTTGGGTAGGTC'))


FASTA = ">sample\nATGC"
result = Parser_Validator(FASTA)
if result is None:
    print('Invalid FASTA input.')
else:
    result_strand_maker = strand_maker(result['sequence'])
    print(result_strand_maker)
    
    