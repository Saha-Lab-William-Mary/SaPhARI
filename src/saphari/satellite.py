"""Family rules and the region search.

Scans an annotated gene list for windows holding enough markers and no forbidden one.
"""
from Bio import SeqIO
import os
import sys

class Satellite:
    
    def __init__(self):
        self.families = []

    def add_family(self, title, proteins=None, length=None, minnumber=None, forbidden=None, specific_distances=None, check_forbidden_flanks=False):
        new_family = self.Family(title, proteins, length, minnumber, forbidden, specific_distances, check_forbidden_flanks)
        self.families.append(new_family)
        return new_family
    
    def get_family(self, title):
        for family in self.families:
            if family.title == title:
                return family
        return None 
    
    def process_files(self, file_list, use_cds, output_type, familiestosearchfor, inputpath, outDir):
        for full_path in file_list:
            if os.path.isfile(full_path):  # Ensure it's a file and not a directory
                file_size = os.path.getsize(full_path)
                print(f"Checking file: {full_path}")
                print(f"File size: {file_size} bytes")

                if file_size > 0:  # Check if the file has non-zero size
                    print(f"File '{full_path}' is ready.")
                    
                    # Derive base_name by stripping any annotation‐pipeline suffix beginning at "_prot_orfed"
                    fname = os.path.basename(full_path)
                    fname_noext = os.path.splitext(fname)[0]
                    if "_prot_orfed" in fname_noext:
                        base_name = fname_noext.split("_prot_orfed")[0]
                    else:
                        base_name = fname_noext

                    for family in self.families:
                        if family.title in familiestosearchfor:
                            if use_cds:
                                matching_lines = family.find_it_gb_CDS(full_path)
                            else:
                                matching_lines = family.find_it(full_path)

                            # Correct output directory for family
                            family_output_dir = os.path.join(inputpath, outDir, 'RESULTS', family.title)
                            os.makedirs(family_output_dir, exist_ok=True)

                            # Construct the output file path correctly
                            if output_type == 'pfpf':
                                family_output_path = os.path.join(
                                    family_output_dir,
                                    f"{base_name}_{family.title}_output.txt"
                                )
                                open_mode = 'w'
                            else:  # 'pf'
                                family_output_path = os.path.join(
                                    family_output_dir,
                                    f"{family.title}_output.txt"
                                )
                                open_mode = 'a'

                            with open(family_output_path, open_mode) as family_output_file:
                                family_output_file.write(
                                    f"Matching lines for family '{family.title}' in file '{full_path}':\n"
                                )
                                family_output_file.writelines(line + '\n' for line in matching_lines)
                                family_output_file.write('\n')  # Add a newline for better separation between files
                else:
                    print(f"File '{full_path}' is empty. Skipping.")
            else:
                print(f"{full_path} is not a file.")

    class Family:
        def __init__(self, title, proteins=None, length=None, minnumber=None, forbidden=None, specific_distances=None, check_forbidden_flanks=False):
            self.title = title
            self.proteins = proteins if proteins else []
            self.length = length
            self.number = minnumber
            self.forbidden = forbidden if forbidden else []
            self.specific_distances = specific_distances if specific_distances else {}
            # New flag: if True, the flanking regions will be checked for forbidden proteins.
            self.check_forbidden_flanks = check_forbidden_flanks

        def set_proteins(self, proteins):
            self.proteins = proteins

        def set_length(self, length):
            self.length = length

        def set_forbidden(self, forbidden):
            self.forbidden = forbidden

        @staticmethod
        def _span(line):
            # (start, stop) for an annotated line, or None
            parts = line.split('|')
            if len(parts) < 3:
                return None
            try:
                return int(parts[1]), int(parts[2])
            except ValueError:
                return None

        def _occurrences(self, spec, region_lines):
            # every span matching spec, which is one name or a tuple of synonyms
            names = spec if isinstance(spec, tuple) else (spec,)
            lowered = [n.lower() for n in names]
            spans = []
            for line in sorted(region_lines):
                low = line.lower()
                if not any(n in low for n in lowered):
                    continue
                span = self._span(line)
                if span is not None:
                    spans.append(span)
            return spans

        def _check_specific_distances(self, region_lines):
            # closest occurrence of each pair must be within its max distance.
            # A pair missing either gene is not checked; minnumber covers presence.
            if not self.specific_distances:
                return True

            for (spec1, spec2), max_distance in self.specific_distances.items():
                spans1 = self._occurrences(spec1, region_lines)
                spans2 = self._occurrences(spec2, region_lines)
                if not spans1 or not spans2:
                    continue
                # 0 when the two genes overlap
                closest = min(
                    max(0, max(a_start, b_start) - min(a_stop, b_stop))
                    for a_start, a_stop in spans1
                    for b_start, b_stop in spans2
                )
                if closest > max_distance:
                    return False
            return True

        def _merge_regions(self, all_regions):
            # One candidate per starting line, so a satellite yields many
            # overlapping ones. Candidates sharing a gene are the same locus.
            components = []
            for region in all_regions:
                lines = set(region[0])
                if not lines:
                    continue
                touching = [c for c in components if c & lines]
                if touching:
                    for c in touching:
                        components.remove(c)
                        lines |= c
                components.append(lines)

            merged = []
            for lines in components:
                spans = [s for s in (self._span(ln) for ln in lines) if s is not None]
                if not spans:
                    continue
                merged.append((lines,
                               min(s for s, _ in spans),
                               max(e for _, e in spans)))
            # genomic order, so REGION 1 is the leftmost locus
            merged.sort(key=lambda r: (r[1], r[2]))
            return merged

        def find_it(self, filepath):
            """Search an annotated TSV from the annotation workflow."""
            with open(filepath, 'r') as file:
                lines = file.readlines()
            return self._search(lines, filepath)

        def find_it_gb_CDS(self, filepath):
            """Search a GenBank file directly, using its CDS product names."""
            lines = []
            with open(filepath, 'r') as file:
                for record in SeqIO.parse(file, "genbank"):
                    for feature in record.features:
                        if feature.type == "CDS":
                            protein_name = feature.qualifiers.get("product", [""])[0]
                            start = int(feature.location.start)
                            stop = int(feature.location.end)
                            lines.append(f"{protein_name}|{start}|{stop}")
            return self._search(lines, filepath)

        def _search(self, lines, filepath):
            """Find every region in one annotated gene list.

            Shared by both input modes, which differ only in how 'lines' is built.
            """
            found_lines = []
            all_regions = []
            def extract_proteins(line):
                line_lower = line.lower()
                proteins_found = set()
                for protein in self.proteins:
                    if isinstance(protein, tuple):
                        if any(p.lower() in line_lower for p in protein):
                            proteins_found.add(protein[0].lower())
                    else:
                        if protein.lower() in line_lower:
                            proteins_found.add(protein.lower())
                return proteins_found

            def contains_forbidden(line):
                line_lower = line.lower()
                for protein in self.forbidden:
                    if protein.lower() in line_lower:
                        return True
                return False

            # Build index mapping line content → index, keeping the first
            # occurrence so a repeated line cannot drag a region boundary
            line_to_index = {}
            duplicates = 0
            for idx, raw_line in enumerate(lines):
                key = raw_line.strip()
                if key in line_to_index:
                    duplicates += 1
                else:
                    line_to_index[key] = idx
            if duplicates:
                sys.stderr.write(
                    f"[WARN] {filepath}: {duplicates} duplicate annotation line(s); "
                    "using the first occurrence of each for region boundaries.\n"
                )

            # Collect all potential regions
            for i, line in enumerate(lines):
                line_parts = line.strip().split('|')
                if len(line_parts) < 3:
                    continue
                start_position = int(line_parts[1])
                
                group_line = []
                protein_counter = set()
                min_stop_position = None
                forbidden_found = False

                for linex in lines[i:]:  # Continue till the end of file
                    linex_parts = linex.strip().split('|')
                    if len(linex_parts) < 3:
                        continue
                    stop_position = int(linex_parts[2])

                    if min_stop_position is None:
                        min_stop_position = stop_position

                    # Check window length
                    if (stop_position - start_position <= self.length):
                        if contains_forbidden(linex):
                            forbidden_found = True
                            break
                        proteins_found = extract_proteins(linex)
                        if proteins_found:
                            group_line.append(linex.strip())
                            protein_counter.update(proteins_found)
                            min_stop_position = stop_position
                    else:
                        # If the current region is too long, break
                        break

                if not forbidden_found and len(protein_counter) >= self.number and len(group_line) > 0:
                    all_regions.append((set(group_line), i, len(group_line), start_position, min_stop_position))

            # one locus per group of overlapping candidates
            unique_regions = self._merge_regions(all_regions)

            # Add auxiliary functions
            def get_flanking_lines(region_start_index, region_end_index):
                previous_flanking = []
                following_flanking = []

                for idx in range(max(0, region_start_index - 5), region_start_index):
                    previous_flanking.append(lines[idx].strip())
                
                for idx in range(region_end_index + 1, min(len(lines), region_end_index + 6)):
                    following_flanking.append(lines[idx].strip())
                
                return previous_flanking, following_flanking

            def split_line_content(line):
                parts = line.split('\t', 1)
                if len(parts) > 1:
                    return [parts[0].strip(), parts[1].strip()]
                return [line.strip()]

            found_lines = []
            for idx, (region_lines, region_start_position, region_end_position) in enumerate(unique_regions):
                if not self._check_specific_distances(region_lines):
                    continue

                group_name = f"{self.title} REGION {idx + 1}"
                found_lines.append(f"\n{group_name}:")
                found_lines.append("=" * len(group_name))

                # Determine indices in the original lines
                region_start_index = min(line_to_index[line] for line in region_lines if line in line_to_index)
                region_end_index = max(line_to_index[line] for line in region_lines if line in line_to_index)

                # Add flanking lines
                previous_flanking, following_flanking = get_flanking_lines(region_start_index, region_end_index)

                if self.check_forbidden_flanks:
                    if any(contains_forbidden(line) for line in previous_flanking + following_flanking):
                        continue

                if previous_flanking:
                    found_lines.append("\nFlanking Genes:")
                    found_lines.append("")
                    for line in previous_flanking:
                        split_lines = split_line_content(line)
                        for split_line in split_lines:
                            if any(protein.lower() in split_line.lower() for protein in self.proteins if not isinstance(protein, tuple)) or \
                               any(p.lower() in split_line.lower() for protein in self.proteins if isinstance(protein, tuple) for p in protein):
                                found_lines.append("CORE PROTEIN: " + split_line)
                            else:
                                found_lines.append(split_line)
                        found_lines.append("")
                        found_lines.append("")

                # Add core region
                found_lines.append("\nCore Protein Region:")
                found_lines.append("")
                for line in lines[region_start_index:region_end_index + 1]:
                    split_lines = split_line_content(line)
                    for split_line in split_lines:
                        if any(protein.lower() in split_line.lower() for protein in self.proteins if not isinstance(protein, tuple)) or \
                           any(p.lower() in split_line.lower() for protein in self.proteins if isinstance(protein, tuple) for p in protein):
                            found_lines.append("CORE PROTEIN: " + split_line)
                        else:
                            found_lines.append(split_line)
                    found_lines.append("")
                    found_lines.append("")

                if following_flanking:
                    found_lines.append("\nFollowing Flanking Genes:")
                    found_lines.append("")
                    for line in following_flanking:
                        split_lines = split_line_content(line)
                        for split_line in split_lines:
                            if any(protein.lower() in split_line.lower() for protein in self.proteins if not isinstance(protein, tuple)) or \
                               any(p.lower() in split_line.lower() for protein in self.proteins if isinstance(protein, tuple) for p in protein):
                                found_lines.append("CORE PROTEIN: " + split_line)
                            else:
                                found_lines.append(split_line)
                        found_lines.append("")
                        found_lines.append("")

            return found_lines

        def __str__(self):
            return f"Family: {self.title}, Length: {self.length}, Proteins: {self.proteins}, Number: {self.number}, Forbidden: {self.forbidden}"
