from collections import Counter
from contextlib  import contextmanager
from pathlib     import Path
from shutil      import copyfileobj

import gzip


SKIP_LABELS = {
    'no_reads': 'No usable reads reached genotyping',
    'low_support': 'Insufficient usable read support',
    'haplogroup': 'Insufficient read support for a haplogroup',
    'unresolved': 'Genotyping did not resolve a call',
}


def debug_log_path(base_path, worker):
    """
    Return the path to a debug log file for a given worker. Worker -1 is the final merged log.

    :param base_path: Path to the base debug log file.
    :param worker: Worker index (0-based) or -1 for the final merged log
    :return: Path to the debug log file for the specified worker.
    """

    base = Path(base_path)
    if worker in (-1, 0):
        return base.with_name(f'{base.name}_debug.log.gz')
    return base.with_name(f'.{base.name}_debug_{worker}.log.gz')


class DebugLog:
    """
    Stream locus blocks and spool read-level soft-clip skips separately.
    """

    def __init__(self, path):
        """
        Initialize the debug log with a path to the output file.

        :param path: Path to the output debug log file.
        """
        self.details   = gzip.open(path, 'wt', encoding='utf-8')
        self.softclips = open(f'{path}.softclips', 'w', encoding='utf-8')
        self.counts    = Counter()
        self.messages  = None

    @contextmanager
    def locus(self, locus_key):
        previous = self.messages
        self.messages = []
        try:
            yield
        finally:
            self.write_locus(locus_key, self.messages)
            self.messages = previous

    def debug(self, message, *args, extra=None):
        section = extra['section'] if extra else 'Diagnostics'
        text    = message % args if args else message
        if self.messages is None:
            print(f'\n=== {section} ===\n{text}', file=self.details)
        else:
            self.messages.append((section, text))

    def write_locus(self, locus_key, messages):
        print(f'\n--- Locus {locus_key} ---', file=self.details)
        sections = {}
        for section, message in messages:
            sections.setdefault(section, []).append(message)
        for section in ('Read support', 'Flank rescue', 'Flank insertions', 'Genotyping', 'Consensus', 'Outcome', 'Diagnostics'):
            if section not in sections:
                continue
            print(f'  [{section}]', file=self.details)
            for message in sections[section]:
                print(f'    {message.removeprefix(locus_key + ";")}', file=self.details)

    def skip_softclip(self, read_name, left_clip, right_clip, cutoff, loci):
        loci  = iter(loci)
        first = next(loci, None)
        if first is None:
            return
        self.counts['clip', 'skipped'] += 1
        self.softclips.write(
            f'Skipped soft-clip processing for read {read_name} (left clip {left_clip} bp, '
            f'right clip {right_clip} bp, cutoff {cutoff} bp). Potentially affected loci {first}'
        )
        for locus in loci:
            self.softclips.write(f', {locus}')
        self.softclips.write('\n')

    def close(self):
        self.details.close()
        self.softclips.close()


def finish_debug_log(base_path, sample, worker_counts):
    """Write one summary and one soft-clip section for the entire sample."""
    parts  = [debug_log_path(base_path, i) for i in range(len(worker_counts))]
    output = parts[0]
    counts = Counter()
    for worker_count in worker_counts:
        counts.update(worker_count)

    # Worker 0 already wrote its locus blocks. Append each worker's gzip member.
    if parts[1:]:
        with output.open('ab') as log:
            for part in parts[1:]:
                with part.open('rb') as reader:
                    copyfileobj(reader, log)
                part.unlink()

    with gzip.open(output, 'at', encoding='utf-8') as log:
        print('\n=== Skipped soft-clip processing ===', file=log)
        has_skips = False
        for part in parts:
            skips = Path(f'{part}.softclips')
            if skips.stat().st_size:
                has_skips = True
                with skips.open(encoding='utf-8') as reader:
                    copyfileobj(reader, log)
            skips.unlink()
        if not has_skips:
            print('None.', file=log)

        print(f'\n=== Sample summary for {sample} ===', file=log)
        reasons   = sorted((SKIP_LABELS[reason], count) for (kind, reason), count in counts.items() if kind == 'skip')
        called    = counts['locus', 'called']
        skipped   = sum(count for _, count in reasons)
        attempted = called + counts['locus', 'no_call']
        print(f'Loci in catalog selection {called + skipped} | Attempted {attempted} | Called {called} | Skipped {skipped}', file=log)
        for reason, count in reasons:
            print(f'  {reason} ({count})', file=log)
        print(f'Soft-clip skip entries {counts["clip", "skipped"]}', file=log)
        for source, label in (('clip', 'soft clips'), ('sa', 'supplementary alignments')):
            print(f'Loci with usable rescue from {label} {counts["rescue", source]} '
                  f'({counts["rescue_called", source]} called)', file=log)
