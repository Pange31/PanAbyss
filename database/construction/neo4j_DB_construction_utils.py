"""Helper classes and functions used by `load_gfa_data_to_csv` (see gfa_to_csv.py).

Vocabulary
  step  : one element of a path (a segment crossed by a genome, in one direction)
  batch : group of steps processed together in memory
  node  : one copy of a segment on a chromosome (s, s_2, s_3, ...)

Sections, in processing order:
  CSV helpers, GFA parsing, temporary files, pass 1 (read GFA),
  pass 2 (decode paths), pass 3 (split into batches), nodes, relations.
"""
import csv
import gzip
import io
import os
import re

import numpy as np

# One record per step, as stored in the temporary batch files
STEP_DTYPE = np.dtype([
    ("seg", "<u4"),  # segment index
    ("g", "<u4"),  # genome code
    ("minus", "u1"),  # 1 if reverse strand ("-" or "<")
    ("rank", "<i8"),  # rank of the step in the genome (<genome>_node column)
    ("pos", "<i8"),  # position of the step (<genome>_position column)
    ("t", "<i8"),  # step number within the chromosome
])

PATH_PIECE_SIZE = 1 << 20  # bytes of path text decoded at a time
ROWS_PER_WRITE = 50_000  # CSV rows built in memory before writing

# Columns of nodes.csv that come before the per-genome columns
FIXED_NODE_HEADER = [
    ":ID", "name:STRING", "max:LONG", "ref_node:STRING", "size:LONG", "chromosome:STRING",
    "position_min:LONG", "position_max:LONG", "genomes:STRING[]", "strandP:STRING[]",
    "strandM:STRING[]", "position_mean:LONG", "flow:DOUBLE",
]

# Used to turn path text into space separated numbers
_WALK_SEPARATORS = bytes.maketrans(b"<>", b"  ")
_PATH_SEPARATORS = bytes.maketrans(b"+-,;", b"    ")



letters_to_num = {
    'UN': '1',
    'DEUX': '2',
    'TROIS': '3',
    'QUATRE': '4',
    'CINQ': '5',
    'SIX': '6',
    'SEPT': '7',
    'HUIT': '8',
    'NEUF': '9',
    'DIX': '10',
    'ONZE': '11',
    'DOUZE': '12',
    'TREIZE': '13',
    'QUATORZE': '14',
    'QUINZE': '15',
    'SEIZE': '16',
    'DIXSEPT': '17',
    'DIXHUIT': '18',
    'DIXNEUF': '19',
    'VINGT': '20'
}

"""
Function to find the genome and chromosome of a P or W line
The P line is supposed to match one of the following pattern :
    - genome#haplotype#chromosome
    - genome.haplotype.chromosome
The W line (to be preferred) : genome = 2nd element of the line +"_" + 3rd element of the line, chromosome = 4th element of the line
If the file concerned only one chromosome with multiple haplotype, chromosome_file parameter should contain the chromosome reference (string)
Parameters :
    - WP_line : W or P line
    - haplotype : is haplotype is true the genome will be named : genome_haplotype, else only genome
    - chromosome_file : if set, the chromosome value is fixed to this value
"""


def get_chromosome_genome(WP_line, haplotype=True, chromosome_file=None):
    ligne_dec = WP_line.split()
    if ligne_dec[0] == 'P' or ligne_dec[0] == 'W':
        chromosome = "0"
        if ligne_dec[0] == 'P':
            if (len(ligne_dec[1].split("#")) > 1):
                name_dec = ligne_dec[1].split("#")
            else:
                name_dec = ligne_dec[1].split(".")
            if haplotype and len(name_dec) > 1:
                genome = name_dec[0] + "_" + name_dec[1]
            else:
                genome = name_dec[0]
            if len(name_dec) > 0:
                chromosome = re.sub("^0*", "", name_dec[-1].upper().replace("CHR", ""))
        else:
            match = re.search(r'(chromosome|chr)\s*([a-zA-Z0-9]+)', ligne_dec[3], re.IGNORECASE)
            if match:
                chromosome = match.group(2)
                chromosome = chromosome.lstrip('0').upper()
                chromosome = chromosome or '0'
                chromosome = letters_to_num.get(chromosome, chromosome)
            else:
                chromosome = '0'
            # chromosome = re.sub("^0*", "", str(ligne_dec[3]).upper().replace("CHR", ""))
            if haplotype:
                genome = ligne_dec[1] + "_" + ligne_dec[2]
            else:
                genome = ligne_dec[1]
    if chromosome_file != None and chromosome_file != "":
        chromosome = chromosome_file
    genome = genome.replace("-", "_")
    return chromosome, genome


"""Add CSV quotes only when needed (same rule as csv.writer)."""
def csv_quote(value):

    if any(char in value for char in ',"\r\n'):
        return '"' + value.replace('"', '""') + '"'
    return value

"""Return last ID + 1, reading only the end of an existing nodes.csv."""
def read_next_node_id(nodes_path):

    if not os.path.isfile(nodes_path):
        return 0
    with open(nodes_path, "rb") as file:
        file_size = file.seek(0, os.SEEK_END)
        block_size = 1 << 16
        while True:
            file.seek(max(0, file_size - block_size))
            lines = file.read().rstrip(b"\r\n").split(b"\n")
            if len(lines) > 1:
                last_id = int(lines[-1].split(b",", 1)[0])
                return last_id + 1
            if block_size >= file_size:
                return 0  # empty file, or header only
            block_size *= 2

"""Map each column name (without its type) to its position. ':ID' becomes 'id'."""
def header_to_columns(header):
    return {title.split(":")[0] or "id": position for position, title in enumerate(header)}

"""Add the columns of new genomes to an existing nodes.csv.

The header gets the new titles and every existing row gets empty values for
them, so that all rows keep the same number of columns (required by Neo4j).
The file is rewritten once, through a temporary file.
Returns the new header.
"""
def add_genome_columns(nodes_path, header, new_genomes):

    new_titles = []
    for genome in new_genomes:
        new_titles += [genome + "_position:LONG", genome + "_node:LONG"]
    extra_commas = b"," * len(new_titles)
    temp_path = nodes_path + ".tmp"
    try:
        with open(nodes_path, "rb") as source, open(temp_path, "wb") as target:
            header_line = source.readline()
            header_body = header_line.rstrip(b"\r\n")
            line_ending = header_line[len(header_body):] or b"\r\n"
            new_titles_text = ",".join(csv_quote(title) for title in new_titles).encode()
            target.write(header_body + b"," + new_titles_text + line_ending)
            for line in source:
                body = line.rstrip(b"\r\n")
                if body:
                    target.write(body + extra_commas + line[len(body):])
        os.replace(temp_path, nodes_path)
    finally:
        if os.path.exists(temp_path):
            os.remove(temp_path)
    return header + new_titles


"""Everything needed to format the rows of nodes.csv."""
class NodeLayout:


    def __init__(self, genome_list, nodes_path):
        """Use the header of an existing nodes.csv, otherwise build a new one."""
        columns = None
        self.added_genomes = []  # genomes whose columns were added to an existing nodes.csv
        if os.path.isfile(nodes_path):
            with open(nodes_path, newline="") as file:
                existing_header = next(csv.reader(file), None)
            if existing_header:
                columns = header_to_columns(existing_header)
                # A previous GFA file may not contain all the genomes of this one
                self.added_genomes = [
                    g for g in genome_list
                    if g != "_MINIGRAPH_" and g + "_position" not in columns]
                if self.added_genomes:
                    existing_header = add_genome_columns(
                        nodes_path, existing_header, self.added_genomes)
                    columns = header_to_columns(existing_header)

        self.header = list(FIXED_NODE_HEADER)
        for genome in genome_list:
            self.header += [genome + "_position:LONG", genome + "_node:LONG"]
        if columns is None:
            columns = header_to_columns(self.header)

        fixed_names = list(header_to_columns(FIXED_NODE_HEADER))
        if [columns.get(name) for name in fixed_names] != list(range(len(fixed_names))):
            raise ValueError("unexpected header in nodes.csv")
        missing = [g for g in genome_list if g != "_MINIGRAPH_" and g + "_position" not in columns]
        if missing:
            raise ValueError(f"genomes missing from the nodes.csv header: {missing}")

        self.genome_list = genome_list
        self.column_count = len(columns)
        self.flow_column = columns["flow"]
        # Column of <genome>_position for each genome code (<genome>_node is the next one)
        self.genome_columns = np.array(
            [columns.get(g + "_position", 0) for g in genome_list], dtype=np.int64)
        # Precomputed strings, to avoid rebuilding them for every row
        self.commas = ["," * count for count in range(self.column_count + 1)]
        genome_count = len(genome_list)
        self.flows = [str(i / genome_count) if genome_count else "0"
                      for i in range(genome_count + 1)]
        self.quote_genomes = any(csv_quote(g) != g for g in genome_list)


# --------------------------------------------------------------------------
# GFA parsing
# --------------------------------------------------------------------------
def is_gzipped(path):
    """True for a gzip (or bgzip) file, detected from its first bytes."""
    with open(path, "rb") as file:
        return file.read(2) == b"\x1f\x8b"


def field_bounds(line, field_index):
    """Return (start, end) of a field in a tab separated line."""
    start = 0
    for _ in range(field_index):
        start = line.index(b"\t", start) + 1
    end = line.find(b"\t", start)
    if end < 0:
        end = len(line.rstrip(b"\r\n"))
    return start, end


"""
Take a whole path of the gfa file and yield successvive pieces without splitting segment names.

The function takes a complete GFA line together with the start and end
positions of the field containing the path. It does not process the
entire path at once. Instead, it yields smaller pieces of the path text,
with a maximum target size defined by PATH_PIECE_SIZE.

The splitting strategy depends on the type of GFA record:
- For a W line (walk), pieces are cut just before the next orientation
  marker ('>' or '<').
- For a P line (path), pieces are cut just after the next comma (',').

Parameters
----------
line : bytes
    Complete GFA line containing the path information.

start : int
    Starting byte position of the path field within the GFA line.

end : int
    Ending byte position of the path field within the GFA line.

is_walk : bool
    Whether the GFA line is a W (walk) record.
    If True, pieces are split before the next '<' or '>'.
    If False, pieces are split after the next comma.

Yields
------
piece : bytes
    A portion of the path field, represented as bytes.
    Each piece contains complete segment names and their orientation
    information. Its size is approximately limited by PATH_PIECE_SIZE,
    except when a larger piece is required to reach the next valid
    splitting position.

Notes
-----
- PATH_PIECE_SIZE is set to 1 MiB (1 << 20 bytes).
- The function is a generator: it yields one piece at a time instead
  of returning a list containing all pieces.
- The function does not decode segment names or orientations. This is
  handled separately by Segments.decode().
- The pieces are processed in their original path order.
- The function does not create new paths; it only splits one path field
  into smaller chunks for memory-efficient processing.
"""
def path_pieces(line, start, end, is_walk):

    while start < end:
        cut = start + PATH_PIECE_SIZE
        if cut >= end:
            cut = end
        elif is_walk:
            # Walk (W line): cut just before the next "<" or ">"
            found = [line.find(b">", cut, end), line.find(b"<", cut, end)]
            found = [position for position in found if position >= 0]
            cut = min(found) if found else end
        else:
            # Path (P line): cut just after the next ","
            comma = line.find(b",", cut, end)
            cut = comma + 1 if comma >= 0 else end
        yield line[start:cut]
        start = cut

"""
Segments of the GFA file: name -> index, and sequence size.

When all names are integers, a numpy lookup table is used (fast, compact).
Otherwise a dictionary is used.
"""
class Segments:
    def __init__(self, names, sizes):
        self.sizes = np.array(sizes, dtype=np.int64)
        self.lookup = None  # numeric names: name -> index
        self.numbers = None  # numeric names: index -> name
        self.names = None  # other names: index -> name
        self.index = None  # other names: name -> index
        self.needs_quotes = False

        # Names with a leading zero ("007") must be kept as text
        all_numeric = bool(names) and all(
            name.isdigit() and (not name.startswith(b"0") or name == b"0") for name in names)
        if all_numeric:
            numbers = np.array(names, dtype=np.int64)
            # Only if the table does not become much bigger than the number of segments
            if numbers.max() < 8 * len(numbers) + 1_000_000:
                self.numbers = numbers
                self.lookup = np.full(numbers.max() + 1, -1, dtype=np.int64)
                self.lookup[numbers] = np.arange(len(numbers))
                return

        self.names = names
        self.needs_quotes = any(b'"' in name or b"," in name for name in names)
        self.index = {name: i for i, name in enumerate(names)}

    def __len__(self):
        return len(self.sizes)

    def names_of(self, indexes):
        """Return the names (str) of an array of segment indexes."""
        if self.numbers is not None:
            return list(map(str, self.numbers[indexes].tolist()))
        return [self.names[i].decode() for i in indexes.tolist()]

    def decode(self, piece, is_walk):
        """Turn a piece of path text into (segment indexes, reverse strand flags)."""
        chars = np.frombuffer(piece, dtype=np.uint8)
        if is_walk:
            is_orientation = (chars == ord(">")) | (chars == ord("<"))
            reverse_char = ord("<")
        else:
            is_orientation = (chars == ord("+")) | (chars == ord("-"))
            reverse_char = ord("-")
        minus = chars[is_orientation] == reverse_char

        if self.lookup is not None:
            # Numeric names: numpy parses all the numbers at once
            separators = _WALK_SEPARATORS if is_walk else _PATH_SEPARATORS
            text = piece.translate(separators)
            numbers = np.fromstring(text.decode(), dtype=np.int64, sep=" ")
            if len(numbers) and (numbers.min() < 0 or numbers.max() >= len(self.lookup)):
                raise KeyError("unknown segment in a path")
            indexes = self.lookup[numbers]
            if len(indexes) and indexes.min() < 0:
                raise KeyError("unknown segment in a path")
        else:
            if is_walk:
                tokens = piece.translate(_WALK_SEPARATORS).split()
            else:
                # Remove the trailing "+" or "-" of each token
                tokens = [t[:-1] for t in piece.replace(b";", b",").split(b",") if t]
            indexes = np.fromiter(map(self.index.__getitem__, tokens), np.int64, len(tokens))

        if len(indexes) != len(minus):
            raise ValueError("malformed path (orientations and segments do not match)")
        return indexes, minus


# --------------------------------------------------------------------------
# Temporary files
# --------------------------------------------------------------------------
"""Append each record to the file of its bucket, keeping the original order."""
def append_by_bucket(records, buckets, file_prefix):

    order = np.argsort(buckets, kind="stable")
    buckets = buckets[order]
    records = records[order]
    values, starts = np.unique(buckets, return_index=True)
    ends = starts[1:].tolist() + [len(records)]
    for value, start, end in zip(values.tolist(), starts.tolist(), ends):
        with open(f"{file_prefix}{value}", "ab") as file:
            records[start:end].tofile(file)

"""Load a temporary file into an array, then delete it."""
def read_and_delete(path, dtype):
    if not os.path.exists(path):
        return np.empty(0, dtype=dtype)
    data = np.fromfile(path, dtype=dtype)
    os.remove(path)
    return data


"""
The function performs the first pass through the GFA file to extract 
segment information and locate chromosome paths. It reads the
file sequentially and identifies two types of records:

- S lines: extract segment names and sequence lengths. If requested,
  write the segment sequences into sequences.csv.
- P/W lines: extract chromosome and genome information and store the
  file offset of each path for later processing.

The function does not decode the paths at this stage. It only records
their locations so that they can be retrieved later by decode_paths().

For gzipped GFA files, P/W lines are copied into an uncompressed
temporary file. This allows efficient random access to paths during
subsequent processing, avoiding slow backward seeking in a gzip file.

Parameters
----------
gfa_file_name : str
    Path to the input GFA file. The file is opened in binary mode.
    Supports plain GFA files and gzipped files when paths_copy is provided.

sequences_path : str
    Path to sequences.csv, where segment sequences are written.

next_id : int
    ID assigned to the first segment written into sequences.csv.
    Incremented for each sequence written.

write_header : bool
    Whether to write the CSV header to sequences.csv.

write_sequences : bool
    Whether segment sequences should be written to sequences.csv.
    Segment names and sizes are collected regardless of this parameter.

chromosome_file : str or None
    Chromosome selection or prefix parameter passed to
    get_chromosome_genome(). Also used to prefix segment names in
    sequences.csv when provided.

haplotype : bool
    Whether haplotype information is considered when extracting
    chromosome and genome information.

progress : object
    Progress-tracking object updated while reading the input file.
    Its update() method receives the number of bytes processed.

paths_copy : str or None, optional
    Path to a temporary file where P/W lines are copied without
    compression when processing a gzipped GFA.
    The stored offsets then refer to this uncompressed copy.
    If None, offsets refer directly to the original GFA file.
    Default is None.

Returns
-------
result : dict
    Dictionary containing the information extracted from the GFA:

    segments : Segments
        Object containing segment names, their indexes and sequence sizes.

    paths : list of tuples
        List of (file_offset, chromosome, genome) tuples.
        Each tuple identifies the location of a P/W line and its
        associated chromosome and genome.

    chromosomes : list
        Chromosome names in order of first appearance in the GFA.

    genomes : set
        Set of genome names found in the P/W records.

    max_s_line : int
        Length in bytes of the longest S line encountered.

    next_id : int
        Next available segment ID after writing sequences.csv.

Notes
-----
- The GFA file is read sequentially, line by line, in binary mode.
- Segment names and sequence lengths are collected from S lines.
- Segment sequences are written only when write_sequences is True.
- The CSV header is written only when write_header is True.
- Chromosome and genome information is extracted from P/W lines.
- Paths are not decoded during this pass. Only their file offsets
  and associated chromosome/genome information are stored.
- For gzipped input, paths_copy must be provided to enable efficient
  random access to P/W lines.
- When paths_copy is used, only P/W lines are copied to the
  uncompressed temporary file.
- The progress tracker is updated approximately every 16 MB read.
"""
def scan_gfa(gfa_file_name, sequences_path, next_id, write_header, write_sequences,
             chromosome_file, haplotype, progress, paths_copy=None):
    names, sizes, paths = [], [], []
    chromosomes, seen_chromosomes, genomes = [], set(), set()
    max_s_line = 0
    name_prefix = chromosome_file + ":" if chromosome_file else ""
    offset = checked = reported = copy_offset = 0

    with open(gfa_file_name, "rb") as raw_file, \
            open(sequences_path, "a", newline="", encoding="utf-8") as sequences_file, \
            open(paths_copy or os.devnull, "wb") as copy_file:
        if paths_copy:
            gfa = io.BufferedReader(gzip.GzipFile(fileobj=raw_file), buffer_size=1 << 20)
        else:
            gfa = raw_file
        writer = csv.writer(sequences_file)
        if write_header:
            writer.writerow([":ID", "name", "sequence:STRING"])

        for line in gfa:
            record_type = line[:1]
            if record_type == b"S":
                max_s_line = max(max_s_line, len(line))
                fields = line.split(None, 3)
                name, sequence = fields[1], fields[2]
                names.append(name)
                sizes.append(len(sequence))
                if write_sequences:
                    writer.writerow((next_id, name_prefix + name.decode(), sequence.decode()))
                    next_id += 1
            elif record_type in (b"P", b"W"):
                chromosome, genome = get_chromosome_genome(
                    line.decode(), haplotype=haplotype, chromosome_file=chromosome_file)
                if chromosome not in seen_chromosomes:
                    seen_chromosomes.add(chromosome)
                    chromosomes.append(chromosome)
                genomes.add(genome)
                if paths_copy:
                    paths.append((copy_offset, chromosome, genome))
                    copy_file.write(line)
                    copy_offset += len(line)
                else:
                    paths.append((offset, chromosome, genome))

            offset += len(line)
            if offset - checked >= 1 << 24:  # refresh the progress bar every 16 MB
                checked = offset
                position = raw_file.tell()
                progress.update(position - reported)
                reported = position
        progress.update(raw_file.tell() - reported)

    return {
        "segments": Segments(names, sizes),
        "paths": paths,
        "chromosomes": chromosomes,
        "genomes": genomes,
        "max_s_line": max_s_line,
        "next_id": next_id,
    }


# --------------------------------------------------------------------------
# Pass 2: decode the paths of one chromosome
# --------------------------------------------------------------------------
"""
Decode chromosome paths from a GFA file and write their steps as binary integers.

The function performs the second pass through the GFA file. It reads the
P/W records identified during the first pass and processes their path
fields to extract the sequence of segment occurrences (steps).

Each step is encoded as an unsigned 32-bit integer using the formula:

    segment_index * 2 + reverse

where segment_index is the numerical index of the segment and reverse
indicates its orientation (0 for forward, 1 for reverse).

The encoded steps are written sequentially to a binary temporary file.
The function also counts how many times each segment occurs and
calculates the position and rank information for each path.

Paths are processed piece by piece using path_pieces() to limit memory
usage. Segment names and orientations are decoded by segments.decode().

Parameters
----------
gfa : file object
    Open GFA file in binary mode. The file must support seek() and
    readline() so that paths can be retrieved using their stored offsets.

chromosome_paths : list of tuples
    List of (file_offset, genome) tuples identifying the P/W records
    to process. Each offset points to the beginning of a GFA line,
    and genome identifies the genome associated with that path.

genome_codes : dict
    Mapping between genome names and their numerical codes.

segments : Segments
    Segment collection used to convert segment names into numerical
    indexes and retrieve their sequence sizes.

steps_path : str
    Path to the temporary binary file where encoded steps are written.
    Each step is stored as an unsigned 32-bit integer.

step_counts : numpy.ndarray
    Array containing the number of occurrences of each segment.
    It is updated in place while processing the paths.

progress : object
    Progress-tracking object updated after each path is processed.
    Its update() method is called once per path.

Returns
-------
path_infos : list of tuples
    One tuple per processed path, containing:

    (genome_code, step_count, start_position, start_rank)

    genome_code : int
        Numerical code identifying the genome.

    step_count : int
        Number of segment occurrences (steps) in the path.

    start_position : int
        Starting physical position of the path within the genome.

    start_rank : int
        Starting step rank of the path within the genome.

Notes
-----
- The function processes each path in its original order.
- Path fields are split into smaller pieces by path_pieces() to avoid
  loading an entire path into memory.
- Segment identifiers and orientations are converted into numerical
  values by segments.decode().
- The orientation is stored as the least significant bit of the
  encoded integer.
- step_counts is modified in place and counts every occurrence,
  including repeated occurrences of the same segment.
- Position and rank are tracked independently for each genome.
- For W records, position updates take into account the contig name
  and the start and end coordinates.
- The function does not create nodes or assign node IDs. It only
  encodes the steps and collects path information for subsequent
  processing.
"""
def decode_paths(gfa, chromosome_paths, genome_codes, segments, steps_path,
                 step_counts, progress):

    path_infos = []
    states = {}  # per genome: current position and rank, previous contig and end

    with open(steps_path, "wb") as steps_file:
        for offset, genome in chromosome_paths:
            gfa.seek(offset)
            line = gfa.readline()
            is_walk = line[:1] == b"W"
            state = states.setdefault(
                genome, {"position": 0, "rank": 0, "contig": b"", "end": 0})

            if is_walk:
                contig = line[slice(*field_bounds(line, 3))]
                start = int(line[slice(*field_bounds(line, 4))])
                end = int(line[slice(*field_bounds(line, 5))])
                # Same position rule as the original implementation
                if state["contig"] != contig:
                    state["position"] += start
                elif state["end"] - start > 0:
                    state["position"] += state["end"] - start
                state["contig"] = contig
                state["end"] = end

            step_count = 0
            path_length = 0
            path_field = 6 if is_walk else 2
            for piece in path_pieces(line, *field_bounds(line, path_field), is_walk):
                indexes, minus = segments.decode(piece, is_walk)
                (indexes * 2 + minus).astype("<u4").tofile(steps_file)
                np.add.at(step_counts, indexes, 1)
                step_count += len(indexes)
                path_length += int(segments.sizes[indexes].sum())

            path_infos.append((genome_codes[genome], step_count, state["position"], state["rank"]))
            state["position"] += path_length
            state["rank"] += step_count
            progress.update()

    return path_infos


# --------------------------------------------------------------------------
# Pass 3: split the steps into batches
# --------------------------------------------------------------------------
"""
Distribute the steps into batch files (b0, b1, ...).

All the steps of a segment go into the same batch.
Returns the number of batches.
"""
def split_into_batches(steps_path, path_infos, segments, step_counts, batch_size, tmp_dir):

    steps_before = np.maximum(np.cumsum(step_counts) - 1, 0)
    batch_of_segment = (steps_before // batch_size).astype(np.int64)
    batch_count = int(batch_of_segment[-1]) + 1

    step_number = 0
    with open(steps_path, "rb") as steps_file:
        for genome_code, path_step_count, position, rank in path_infos:
            done = 0
            while done < path_step_count:
                # Read the next chunk of steps.
                count = min(batch_size, path_step_count - done)
                encoded = np.fromfile(steps_file, dtype="<u4", count=count)

                # Decode steps and initialize their records.
                records = np.empty(len(encoded), dtype=STEP_DTYPE)
                records["seg"] = encoded >> 1
                records["minus"] = encoded & 1
                records["g"] = genome_code
                step_sizes = segments.sizes[records["seg"]]
                step_ends = np.cumsum(step_sizes)
                records["pos"] = position + step_ends - step_sizes
                position += int(step_ends[-1])
                records["rank"] = np.arange(rank + done, rank + done + len(encoded))
                records["t"] = np.arange(step_number, step_number + len(encoded))

                # Write each record to its corresponding batch.
                append_by_bucket(records, batch_of_segment[records["seg"]], f"{tmp_dir}/b")
                done += len(encoded)
                step_number += len(encoded)
    os.remove(steps_path)
    return batch_count


# --------------------------------------------------------------------------
# Nodes
# --------------------------------------------------------------------------
"""
Sort the steps of a batch so that the steps of a node are contiguous.

The n-th time a genome crosses a segment belongs to the n-th copy of the node.
Returns (sorted records, copy number of each step, start index of each node).
"""
def sort_steps_by_node(records):

    step_count = len(records)

    # 1. Sort by segment and genome to number the passages of each genome
    records = records[np.lexsort((records["t"], records["g"], records["seg"]))]
    new_group = np.ones(step_count, dtype=bool)
    new_group[1:] = ((records["seg"][1:] != records["seg"][:-1])
                     | (records["g"][1:] != records["g"][:-1]))
    index = np.arange(step_count)
    group_start = np.maximum.accumulate(np.where(new_group, index, 0))
    copies = index - group_start  # 0 for the first passage, 1 for the second...

    # 2. Sort by node = (segment, copy number)
    order = np.lexsort((records["t"], copies, records["seg"]))
    records, copies = records[order], copies[order]

    new_node = np.ones(step_count, dtype=bool)
    new_node[1:] = ((records["seg"][1:] != records["seg"][:-1])
                    | (copies[1:] != copies[:-1]))
    return records, copies, np.flatnonzero(new_node)

"""
Remember which node each step belongs to (files t0, t1, ...), for relations.
"""
def save_node_ids(records, node_starts, first_node_id, batch_size, tmp_dir):

    new_node = np.zeros(len(records), dtype=bool)
    new_node[node_starts] = True
    step_node_ids = first_node_id + np.cumsum(new_node) - 1

    pairs = np.empty((len(records), 2), dtype="<i8")
    pairs[:, 0] = records["t"]
    pairs[:, 1] = step_node_ids
    append_by_bucket(pairs, records["t"] // batch_size, f"{tmp_dir}/t")

"""
Compute the node attributes and write the rows of one batch to nodes.csv.

Returns the highest position_mean of the batch.
"""
def write_node_rows(node_file, records, copies, node_starts, first_node_id, chromosome,
                    segments, layout, chromosome_file, chromosome_prefix, progress):

    step_count = len(records)
    node_count = len(node_starts)

    # ---- Node attributes (one value per node) ----
    node_ends = np.append(node_starts[1:], step_count)
    node_segments = records["seg"][node_starts]
    node_copies = copies[node_starts]
    position_min = np.minimum.reduceat(records["pos"], node_starts)
    position_max = np.maximum.reduceat(records["pos"], node_starts)
    position_mean = np.add.reduceat(records["pos"], node_starts) // (node_ends - node_starts)
    minus_count = np.add.reduceat(records["minus"].astype(np.int64), node_starts)
    # "max" = number of copies, stored on the first copy only (1 on the others)
    node_max = np.ones(node_count, dtype=np.int64)
    first_copies = np.flatnonzero(node_copies == 0)
    node_max[first_copies] = np.diff(np.append(first_copies, node_count))

    # ---- Per-genome columns: steps of each node sorted by column ----
    node_of_step = np.repeat(np.arange(node_count), node_ends - node_starts)
    columns = layout.genome_columns[records["g"]]
    by_column = np.lexsort((columns, node_of_step))
    columns = columns[by_column]
    # Number of commas before each "position,rank" pair
    commas_before = np.empty(step_count, dtype=np.int64)
    commas_before[1:] = columns[1:] - columns[:-1] - 1
    commas_before[node_starts] = columns[node_starts] - layout.flow_column
    # Number of commas after the last pair of each node
    commas_after = layout.column_count - 2 - columns[node_ends - 1]

    # ---- Text of the rows, built by blocks to limit memory ----
    commas = layout.commas
    flows = layout.flows
    add_prefix = chromosome_prefix or chromosome_file
    chromosome_csv = csv_quote(chromosome)
    quote_names = segments.needs_quotes or chromosome_csv != chromosome

    for block_start in range(0, node_count, ROWS_PER_WRITE):
        block_end = min(block_start + ROWS_PER_WRITE, node_count)
        block = slice(block_start, block_end)
        first_step = int(node_starts[block_start])
        last_step = int(node_ends[block_end - 1])
        steps = slice(first_step, last_step)

        genome_labels = list(map(layout.genome_list.__getitem__, records["g"][steps].tolist()))
        minus = records["minus"][steps].tolist()
        sorted_steps = by_column[steps]
        position_pairs = list(map("%s%d,%d".__mod__, zip(
            map(commas.__getitem__, commas_before[steps].tolist()),
            records["pos"][sorted_steps].tolist(),
            records["rank"][sorted_steps].tolist())))

        rows = []
        # Plain Python lists are much faster to loop over than numpy arrays
        node_values = zip(
            range(first_node_id + block_start, first_node_id + block_end),
            segments.names_of(node_segments[block]),
            segments.sizes[node_segments[block]].tolist(),
            node_copies[block].tolist(),
            node_max[block].tolist(),
            (node_starts[block] - first_step).tolist(),
            (node_ends[block] - first_step).tolist(),
            position_min[block].tolist(),
            position_max[block].tolist(),
            position_mean[block].tolist(),
            minus_count[block].tolist(),
            commas_after[block].tolist(),
        )
        for (node_id, ref_node, size, copy, copy_count, start, end,
             pos_min, pos_max, pos_mean, reverse_count, end_commas) in node_values:
            # Names: "segment" or "chromosome:segment", plus "_2", "_3"... for copies
            name = chromosome + ":" + ref_node if add_prefix else ref_node
            if chromosome_file:
                ref_node = name
            if copy:
                name = f"{name}_{copy + 1}"

            genomes = ";".join(genome_labels[start:end])
            if not reverse_count:  # most common case: all forward
                strand_plus, strand_minus = genomes, ""
            elif reverse_count == end - start:  # all reverse
                strand_plus, strand_minus = "", genomes
            else:
                oriented = list(zip(genome_labels[start:end], minus[start:end]))
                strand_plus = ";".join([g for g, is_minus in oriented if not is_minus])
                strand_minus = ";".join([g for g, is_minus in oriented if is_minus])

            if quote_names:
                name, ref_node = csv_quote(name), csv_quote(ref_node)
            if layout.quote_genomes:
                genomes = csv_quote(genomes)
                strand_plus = csv_quote(strand_plus)
                strand_minus = csv_quote(strand_minus)

            # Same column order as FIXED_NODE_HEADER, then the per-genome columns
            rows.append(
                f"{node_id},{name},{copy_count},{ref_node},{size},{chromosome_csv},"
                f"{pos_min},{pos_max},{genomes},{strand_plus},{strand_minus},"
                f"{pos_mean},{flows[end - start]}"
                f"{''.join(position_pairs[start:end])}{commas[end_commas]}\r\n")

        node_file.write("".join(rows))
        progress.update(last_step - first_step)

    return int(position_mean.max())


# --------------------------------------------------------------------------
# Relations
# --------------------------------------------------------------------------
"""
Link consecutive steps of each path, remove duplicates, write relations.csv.

Returns the number of relations written.
"""
def write_relations(relations_file, path_infos, first_node_id, total_steps, batch_count,
                    batch_size, tmp_dir, progress):

    path_lengths = [step_count for _, step_count, _, _ in path_infos]
    path_starts = np.cumsum([0] + path_lengths)[:-1]

    # 1. Build the (source, target) pairs, chunk by chunk
    previous_node = None
    for chunk in range((total_steps + batch_size - 1) // batch_size):
        chunk_start = chunk * batch_size
        chunk_size = min(batch_size, total_steps - chunk_start)

        # Put the node IDs back in path order
        saved = read_and_delete(f"{tmp_dir}/t{chunk}", "<i8").reshape(-1, 2)
        targets = np.empty(chunk_size, dtype=np.int64)
        targets[saved[:, 0] - chunk_start] = saved[:, 1]
        del saved

        sources = np.empty(chunk_size, dtype=np.int64)
        sources[1:] = targets[:-1]
        sources[0] = -1 if previous_node is None else previous_node
        previous_node = int(targets[-1])

        # No link between the end of a path and the start of the next one
        keep = np.ones(chunk_size, dtype=bool)
        first, last = np.searchsorted(path_starts, [chunk_start, chunk_start + chunk_size])
        keep[path_starts[first:last] - chunk_start] = False

        # Each pair is packed into a single integer: source in the high 32 bits
        sources = sources[keep] - first_node_id
        targets = targets[keep] - first_node_id
        keys = np.unique((sources << 32) | targets)
        append_by_bucket(keys, (keys >> 32) % batch_count, f"{tmp_dir}/r")
        progress.update()

    # 2. Remove duplicates bucket by bucket, then write
    relation_count = 0
    for bucket in range(batch_count):
        keys = np.unique(read_and_delete(f"{tmp_dir}/r{bucket}", np.int64))
        relation_count += len(keys)
        for start in range(0, len(keys), ROWS_PER_WRITE):
            part = keys[start:start + ROWS_PER_WRITE]
            sources = ((part >> 32) + first_node_id).tolist()
            targets = ((part & 0xFFFFFFFF) + first_node_id).tolist()
            relations_file.write("".join(
                f"{source},{target},gfa_link\r\n" for source, target in zip(sources, targets)))
        progress.update()

    return relation_count
