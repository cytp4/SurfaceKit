"""Output-only selection for 05/04; never changes an adsorption geometry."""
from collections import Counter
from copy import deepcopy
import re


def parse_adsorbate_counts(text, available):
    available = set(available)
    if text.strip().lower() == 'all':
        return sorted(available)
    selected = set()
    for token in text.replace(',', ' ').split():
        match = re.fullmatch(r'(\d+)(?:[-:](\d+))?', token)
        if not match:
            raise ValueError('Use one count, several counts, an inclusive range (21-30), or all.')
        low = int(match[1]); high = int(match[2] or match[1])
        if low > high:
            raise ValueError('Count ranges must be increasing.')
        values = {n for n in available if low <= n <= high}
        if not values:
            raise ValueError(f'No available count matches {token}. Available: {sorted(available)}')
        selected.update(values)
    if not selected:
        raise ValueError(f'Choose from available counts: {sorted(available)}')
    return sorted(selected)


def support_classification(combo, loaded):
    """Classify actual support overlap, not the candidate-family name.

    Mixed and non-applicable structures remain in 'all', but are not falsely
    labelled as uniformly sharing or uniformly non-sharing edge hollows.
    """
    provenance = loaded['provenance']
    edges = set()
    for channel in loaded['geometry'].metrics['channels']:
        edges.update(channel['inner_output_indices_1based'])
        edges.update(channel['outer_output_indices_1based'])
    channel_supports = set()
    for site in combo:
        ids = set(site.get('support_indices_1based', []))
        labels = {provenance[i-1] for i in ids}
        both = (bool(labels & {'shifted_interior','boundary_shifted_side'}) and
                bool(labels & {'unshifted_interior','boundary_unshifted_side'}))
        if site.get('site_label') == 'four_support' or (
                site.get('region') in {'boundary','cross_boundary'} and both and
                site.get('site_label') != 'junction'):
            channel_supports.update(ids)
    shared = []; nonshared = []
    for index, site in enumerate(combo):
        ids = set(site.get('support_indices_1based', []))
        if (site.get('region') not in {'shifted_interior','unshifted_interior'} or
                site.get('raw_site_type') != 'hollow' or not ids.intersection(edges)):
            continue
        (shared if ids.intersection(channel_supports) else nonshared).append(index+1)
    if not channel_supports or not (shared or nonshared):
        kind = 'not_applicable'
    elif shared and nonshared:
        kind = 'mixed'
    else:
        kind = 'shared' if shared else 'nonshared'
    return dict(edge_support_class=kind, shared_edge_adsorbates_1based=shared,
                nonshared_edge_adsorbates_1based=nonshared,
                channel_support_indices_1based=sorted(channel_supports))


def output_filter_inventory(preview, counts=None):
    counts = None if counts is None else set(counts)
    by_count = Counter(); classes = Counter()
    for entry in preview['_prepared_batch']['entries']:
        if entry.get('error'):
            continue
        plan = entry['prepared_plan']
        for combo in plan['combos']:
            by_count[len(combo)] += 1
            if counts is None or len(combo) in counts:
                classes[support_classification(combo, plan['loaded'])['edge_support_class']] += 1
    return dict(counts=dict(sorted(by_count.items())), support_classes=dict(classes))


def filter_compressed_preview(preview, counts='all', edge_support='all'):
    if edge_support not in {'all','nonshared','shared'}:
        raise ValueError('edge_support must be all, nonshared or shared.')
    available = output_filter_inventory(preview)['counts']
    selected = parse_adsorbate_counts(counts, available) if isinstance(counts,str) else parse_adsorbate_counts(
        ' '.join(str(n) for n in counts), available)
    batch = dict(preview['_prepared_batch']); entries = []
    for original in batch['entries']:
        entry = dict(original); entries.append(entry)
        if entry.get('error'):
            continue
        old = original['prepared_plan']; plan = dict(old)
        audit = deepcopy(old['strict_audit']); records = []
        for index, combo in enumerate(old['combos']):
            classification = support_classification(combo, old['loaded'])
            if len(combo) in selected and (edge_support == 'all' or classification['edge_support_class'] == edge_support):
                score = deepcopy(audit['combination_scores'][index])
                score['output_filter_audit'] = dict(classification, original_combination_index=index+1,
                    selected_adsorbate_counts=selected, selected_edge_support=edge_support)
                records.append((combo, score))
        plan['combos'] = [c for c,s in records]
        plan['sites'] = [s for c in plan['combos'] for s in c]
        audit['combination_scores'] = [s for c,s in records]
        from .adsorption_coordinated import _fingerprint
        audit['unique_lateral_configuration_count'] = len({_fingerprint(old['loaded']['structure'], c, False)
                                                          for c in plan['combos']})
        audit['candidate_family_counts'] = dict(Counter(s.get('candidate_family','regional') for c,s in records))
        audit['output_filter'] = dict(adsorbate_counts=selected, edge_support=edge_support,
            original_count=len(old['combos']), retained_count=len(records))
        plan['strict_audit'] = audit; entry['prepared_plan'] = plan
        item = dict(entry['preview']); entry['preview'] = item
        item.update(combination_count=len(records), output_variant_count=len(records),
            unique_lateral_configuration_count=audit['unique_lateral_configuration_count'],
            site_count=len(plan['sites']), sites=plan['sites'], strict_c3_audit=audit,
            estimated_output_disk_MiB=round(len(records)*float(item.get('estimated_output_disk_MiB',0))/max(1,len(old['combos'])),1),
            large_output_confirmation_required=len(records)>batch['settings'].get('large_output_threshold',100))
        if not records:
            entry['error'] = 'No candidates match the selected output count/support filters (search was not rerun).'
    batch['entries'] = entries
    result = dict(preview); result['_prepared_batch'] = batch
    total = sum(len(e['prepared_plan']['combos']) for e in entries if not e.get('error'))
    result.update(combination_count=total,
        estimated_output_disk_MiB=round(sum(e['preview']['estimated_output_disk_MiB'] for e in entries if not e.get('error')),1),
        large_output_confirmation_required=total>batch['settings'].get('large_output_threshold',100),
        sources=[{k:v for k,v in e.items() if k!='prepared_plan'} for e in entries])
    return result


def prompt_compressed_output_filter(preview, ask_text, ask_choice):
    inventory = output_filter_inventory(preview)
    if not inventory['counts']:
        return preview
    print('\nAvailable adsorbate counts (count: candidate structures): '+str(inventory['counts']))
    while True:
        try:
            counts = parse_adsorbate_counts(ask_text('Output adsorbate counts (21, 21 24, 21-30, or all)', 'all'), inventory['counts'])
            break
        except ValueError as exc:
            print(f'[ERROR] {exc}')
    classes = output_filter_inventory(preview, counts)['support_classes']
    print('\nEdge-hollow support classes after count selection: '+str(classes))
    print('  1  All positions [default]')
    print('  2  No edge hollow shares substrate supports with channel adsorbates (figure 1)')
    print('  3  All edge hollows share substrate supports with channel adsorbates (figure 2)')
    print('Mixed or non-applicable structures are retained only by All; support means the audited geometric support set.')
    while True:
        kind = ask_choice('Edge-hollow position filter', ['all','nonshared','shared'], 'all',
                          aliases={'1':'all','2':'nonshared','3':'shared'})
        if kind == 'all' or classes.get(kind,0):
            return filter_compressed_preview(preview, counts, kind)
        print(f'[ERROR] No {kind} candidates at these counts. Available support classes: {classes}')
