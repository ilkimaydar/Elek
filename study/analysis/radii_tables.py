"""Writes the two tables on the change of the table of radii from the run 47 (../results/47_two_tables_of_radii/result.json): the rule on Omega and size mismatch, and the same with an electron count below 6.87.
Usage: python3 -B radii_tables.py OUT=folder"""
import csv, json, os, sys
A = dict(a.split('=', 1) for a in sys.argv[1:]); HERE = os.path.dirname(os.path.abspath(__file__)); OUT = A.get('OUT', os.path.join(HERE, '..', '..', 'results_elek', 'tables'))
ROWS = json.load(open(os.path.join(HERE, '..', 'results', '47_two_tables_of_radii', 'result.json'), encoding='utf-8'))['rows']
KEYS = 'in_use,then,eps_pm,certain,certain_share,certain_still_pass,possible,possible_over_accepted,possible_holds_of_the_new,accepted,accepted_then,both,library'.split(',')
for name, rule in (('two_tables_all_errors.csv', 'Omega and mismatch'), ('two_tables_second_rule.csv', 'Omega, mismatch, VEC < 6.87')):
    rows = []
    for r in ROWS:
        if r['question'] != rule:
            continue
        x = dict(in_use=r['in_use'], then=r['then'])
        if 'eps' in r:                                                    # alloys accepted with every table within eps (certain) and with at least one (possible)
            x.update(eps_pm=r['eps'], certain=r['every_table'], certain_share=r['share_every'], certain_still_pass=r['still_pass'], possible=r['some_table'], possible_over_accepted=r['some_over_accepted'], possible_holds_of_the_new=r['new_ones_known'])
        else:                                                             # the table as printed
            a = r['accepted']
            x.update(eps_pm=0, certain=a, certain_share=1.0, certain_still_pass=r['both'] / a, possible=a, possible_over_accepted=1.0, possible_holds_of_the_new=r['both'] / r['accepted_then'], accepted=a, accepted_then=r['accepted_then'], both=r['both'], library=r['library'])
        rows.append(x)
    with open(os.path.join(OUT, name), 'w', newline='', encoding='utf-8') as h:
        w = csv.DictWriter(h, KEYS); w.writeheader(); w.writerows(rows)
    print(name, len(rows))
