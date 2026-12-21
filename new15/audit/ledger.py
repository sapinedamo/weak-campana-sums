"""Source index for a flat amsart source. Python 3.10+.
Run python ledger.py main.tex --output audit --baseline old.tsv
Options --aux, --overrides (JSON keyed by label), --specialized (e.g. cyclic,degree24),
--strict. Use --specialized only if the indicated specializations are proved in the text.
A source map, not a mathematical proof checker.
"""
import re, csv, json, argparse, hashlib
from pathlib import Path
from bisect import bisect_right
base=Path(__file__).resolve().parent
def args():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('tex',type=Path)
    ap.add_argument('--aux',type=Path)
    ap.add_argument('--output',type=Path,default=base/'out')
    ap.add_argument('--baseline',type=Path,default=base/'baseline.tsv' if (base/'baseline.tsv').exists() else base.parent/'r2/audit/results.tsv')
    ap.add_argument('--overrides',type=Path)
    ap.add_argument('--specialized', default='', help='Comma-separated list of specializations derived in the text: cyclic,degree12,degree24,degree48')
    ap.add_argument('--strict',action='store_true')
    return ap.parse_args()

def clean(s):return re.sub(r'\s+',' ',s).strip()
def unique(x):return list(dict.fromkeys(x))
def refs(x):return unique(re.findall(r'\\(?:ref\*?|eqref|prooflink|autoref)\{([^}]+)\}',x))
def cites(x):return unique(c.strip() for bunch in re.findall(r'\\cite(?:\[[^\]]*\])?\{([^}]+)\}',x) for c in bunch.split(','))
def txt(f):return f.read_text(encoding='utf-8')
def save(path,rows,fields):
    with path.open('w',encoding='utf-8',newline='') as o:
        w=csv.DictWriter(o,fields,delimiter='\t',lineterminator='\n',extrasaction='ignore')
        w.writeheader();w.writerows(rows)
def status(label,env,ctx,special):
    if env in ('hyp','hypothesis'):return 'assumption'
    c=ctx.lower()
    if c.startswith('finite computation without'):return 'finite computation within the specified sets or range'
    if c.startswith('classical'):return 'classical arithmetic independent of the spectral comparison'
    if c.startswith('local or elementary'):return 'local or elementary within the stated scope'
    if c.startswith('arithmetic identity') or c.startswith('matrix or algebraic'):
        return 'algebraic identity with a separate arithmetic application' if 'arithmetic transfer' in c else 'algebraic result for the stated data'
    if c.startswith('exact finite range'):return 'exact finite statement plus a classification using the separate analytic input'
    if c.startswith('finite filter comparison'):return 'finite comparison followed by an application to the height reduction'
    if c.startswith('cover') or 'axiom' in c or 'counted' in c:return 'conditional on the specified inputs'
    if label=='main:k':return 'distinct analytic routes for the unit gap. Relative input for the variable gap'
    if label=='wild:routes':return 'two sufficient routes. Each uses an additional external result'
    if c.startswith('local'):return 'local result under the stated rules'
    if label=='as19:mass':return 'direct inequality for a dominant line. Conditional for the remaining data'
    if label.startswith(('cy19:lift','cy19:floor','as19:')):return 'specialization or implication using the cited external results'
    need=[x for x,y in [('cyclic','cyclic'),('degree12','degree 12'),('degree24','degree 24'),('degree48','degree 48')] if y in c]
    if need:
        missing=[x for x in need if x not in special]
        if not missing:return 'uses the derived specialization and the other cited inputs in its scope'
        return 'requires the stated comparison input for '+', '.join(x.replace('degree','degree ') for x in missing)
    if 'framed' in c:return 'relative to the framed comparison'
    return 'consult the statement and its standing inputs'
EXACT={
    'main:m':'Cyclic comparison and the symmetric finite exclusion. The second spacing term uses only the comparison',
    'main:n':'Cyclic and restricted degree 12 comparisons. Two interval tests with separate profiles',
    'main:o':'Restricted degree 12 comparison. Additional finite checks in the primitive case',
    'main:q':'Cyclic comparison on two branches and the full fibre of R with finite certificates',
    's12:main':'Cyclic comparison, exact order-six reduction, and signed rectangle search',
    's11:main':'Cyclic comparison, the twelve-full result, binary-length windows and power-residue tests',
    's11:cone':'Cyclic comparison on both fibres including the order-eleven charges',
    's11:lookup':'Local or elementary power-residue test after removing small primes',
    's11:charges':'Cyclic comparison and local short-order charges',
    's11:law':'Cyclic comparison. At orders eleven and twelve the normalized bound uses the finite exclusion',
    's11:distance':'Cyclic comparison with the finite exclusion for the order-eleven and order-twelve results',
    's11:sixgap':'Cyclic comparison on two branches and short-order bounds',
    'grow:main':'Cyclic comparison on both fibres. At small heights the all-height statements use the relevant finite exclusions',
    'grow:rad':'Cyclic comparison and the twelve-full finite exclusion',
    'grow:parity':'Cyclic comparison, parity adjustments and the twelve-full finite exclusion',
    'mk19:main':'Restricted degree 12 comparison. Complete finite search after the height bound for A>C',
    'sv:pass':'Local or elementary modular test. No height comparison required',
    'sv:finite':'Finite computation without a height comparison. Four listed rectangles',
    'sv:boxes':'Cyclic comparison, local rules and list computation. Uses the earlier adjacent thresholds',
    'sv:full':'Cyclic comparison, local rules and the signed tests on the four rectangles',
    'sv:rates':'Cyclic comparison, the exclusion at equal orders, and the propagation bound',
    'sv:transfer':'Cyclic comparison. The uniform and exceptional-support estimates also use the finite exclusion. The affine estimate is separate',
    'sv:coeff':'Cyclic comparison and estimates for exceptional orders. The second sharper bound uses the finite exclusion',
    'sv:gcd':'Cyclic comparison and estimates for exceptional orders. Power-only bounds also use the finite exclusion',
    'sv:powers':'Cyclic comparison, the finite exclusion and congruences on the common divisor',
    'sv:gap':'Cyclic comparison. The bound with exponent 2/275 also uses the finite exclusion',
    'au19:twists':'Degree 24 comparison and local rules. Uses the last binary interval only',
    'as19:quadratic':'Local or elementary argument using the height of a rational function, conjugation and prime orders',
    'as19:volume':'Local volume and different correction under the specified frame rules',
    'as19:subset':'Local or elementary determinant estimate and product formula',
    'as19:mass':'A dominant line suffices for the direct argument. Other data require the restricted stable comparison',
    'as19:pairs':'Finite computation without a height comparison beyond the elementary quadratic obstruction',
    'as19:input':'Restricted stable comparison for the stated orders and metric',
    'cy19:floor':'Framed cyclic comparison and the two stability inequalities',
    'cy19:lift':'Cyclic comparison. Ordinary local tests and direct flag witnesses',
    'cy19:full':'Cyclic comparison on the twelve sheets. Uses the arithmetic of R and no unrestricted profile',
    'cy19:boxes':'Cyclic comparison on the twelve sheets, and a reverse cyclic estimate',
    'cy19:ranges':'Cyclic comparison on the twelve sheets, reverse bound and rational arithmetic',
    'hot19:pair':'Local estimate at two and three, using the common kernels',
    'hot19:bound':'Degree 12 comparison on map R, local tests and multiplicity conditions',
    'hot19:refine':'Local arithmetic at two and three. Its use in the global estimate requires the degree 12 comparison',
    'tw:main':'Joint cyclic and degree 12 comparisons with signed interval searches',
    'tw:arch':'Local or elementary bound at infinity from the two roots and concavity',
    'tw:windows':'Joint cyclic and degree 12 comparisons with integer interval bounds',
    'tw:nine':'Finite computation without a height comparison within the nine-full intervals',
    'tw:three':'Local or elementary prime multiplicity argument',
    'tw:eight':'Finite computation without a height comparison within the exact-order-eight intervals',
    'tw:charge':'Degree 12 comparison for general outputs with simple prime factors. Local calculation applies separately to the cyclic estimate',
    'tw:law':'Joint cyclic and degree 12 comparisons on signed inputs. Propagation of a given lower bound',
    'tw:rates':'Joint cyclic and degree 12 comparisons and the exclusion at the stated orders',
    'ap19:main':'Degree 12 comparison and local rules after removal of a common divisor',
    'ap19:empty':'Degree 12 comparison and finite checks of the primitive range',
    'ap19:input':'Restricted degree 12 comparison applied after removing common factors. Includes the quadratic obstruction',
    'in:cyc':'Cyclic comparison with the indicated local rules',
    'g18:input':'Relative degree 48 comparison and local rules',
}
SCOPES={
   'sv:':'Cyclic comparison and local rules. Finite checks where invoked',
   'tw:':'Joint cyclic and degree 12 comparisons where invoked. See the statement for scope',
   'mx:':'Cyclic comparison and signed rectangle search where required',
   'mk19:':'Restricted degree 12 comparison with the stated bounds and finite search',
   'cy19:':'Reduction involving the stated cyclic or framed comparison',
   'as19:':'Reduction involving the stated spectral comparison',
   'hot19:':'Degree 12 comparison on map R where invoked. See statement for scope',
   'ap19:':'Degree 12 comparison on map R with the hypotheses of the progression bound',
}
NOTES={
  's18:project':'Checked descending iteration of monotone maxima and empty-list stop.',
  's18:lists':'Checked refunds at orders 7,9,11,13 and even orders. Rounding and fixed-point order reviewed at source level.',
  's18:main':'Checked logical cover, signed keys and prime-order filter at source level. Device runs were not independently repeated in this review.',
  's18:law':'Checked the scaling argument for both signs of the excess.',
  's18:rates':'Exclusion inherits the analytic comparison.',
  's18:sixproof':'Checked inactive order 13 versus other even denominator orders and exact-order reduction.',
  's18:six':'Checked descent from the known even case of orders 14 to 13 and 12. Finite runs rely on stored logs.',
  's18:sixrates':'Reviewed the parity-specific bounds on the simple part.',
  'd18:digits':'Checked both digit estimates including q<1 and vanishing digits.',
  'd18:weighted':'Checked common shift, endpoint minima, the last slot, and the rational target case.',
  'd18:cut':'Checked passage from the weighted table to the integrated gain and the use of the large root cutoff.',
  'd18:classification':'Checked the distinction between noncube search and separate cube bound.',
  'm18:main':'Reviewed disjoint enumeration by sixth powers, exact screen and product tree at source level. Full enumeration was not independently repeated in this review.',
  'm18:region':'Checked the exceptional order at three including the upper bound on the denominator.',
  'm18:polar':'Reviewed the ternary pole correction, the real envelope and the order shortfall. Uses the separate degree 24 comparison.',
  'm18:intervals':'Reviewed the direction of integer rounding, separate class at order seven and inclusion of endpoints.',
  'm18:rates':'Rates require exclusion in the stated regime. Further orders require their own exclusion.',
  'g18:prop':'Checked decreasing recursion and integrality in the selected frame.',
  'g18:word':'Checked exact contact in the reverse update and the bin directions.',
  'g18:bad':'Reviewed branch depths and coefficient substitutions. Relative frame and coefficient rules are assumed.',
  'g18:main':'Reviewed restoration of common divisor and tame pole correction.',
  'g18:unit':'Depends on degree 48 input and interval computation.',
  'r18:prime':'Checked separation of the exceptional savings from the good-prime sum.',
  'h18:orders':'Reviewed the secant estimate and short-order charge.',
  'h18:ap':'Reviewed common divisor removal and the square gap valuation.',
  'h18:steps':'Reviewed which term controls ternary intervals, extra dyadic gain and exceptional prime logic.',
  'sv:boxes':'Reviewed the exact-order reduction and the dyadic classes at source level.',
  'sv:pass':'Checked the signs, the retained exponents and the effect of powers of two.',
  'sv:finite':'Reviewed coverage by the four prime ranges, the exceptional (2,3) partition and the bit tests at source level. Device runs were not independently repeated in this review.',
  'sv:rates':'Reproduced the three integer certificates and the full signed count.',
    'sv:transfer':'Replayed the bounds for exceptional orders and the constants. Reviewed the distinction between larger and smaller heights.',
    'sv:coeff':'Checked reduction by the gcd and the support of short orders after multiplication.',
    'sv:gcd':'Checked both defects after division by the gcd and the separate case D=1.',
    'sv:powers':'Checked the congruence at a simple prime of the quotient.',
    'sv:gap':'Checked the common divisor exponent and each power in the two lower bounds.',
  'prior17:gap':'Replayed the rational constants after removing floating point division in the target-height coefficient.',
  'prior17:unit':'Replayed all five cutoff calculations using rational target-height coefficients.',
  'prior17:twelve':'Replayed both mixed-height checks using rational target-height coefficients.',
  'wild:main':'Replayed the rational exceptional-prime bounds. Floating point guesses for error levels are checked by rational powers.',
  'au19:twists':'Checked the extra gain on the double pair, all thirty order classes and 13,698,586 signed neighbours in the last interval.',
  'as19:quadratic':'Reviewed the conjugation argument, the small denominator exceptions and the prime factors of the two quadratic forms.',
    'as19:pairs':'Replayed the integer certificates for the two forms.',
    'as19:mass':'Replayed the numerical margins. The stable comparison away from the dominant case is a separate input.',
    'cy19:lift':'Reviewed the order of quantifiers for roots and embeddings and the product formula normalization.',
    'cy19:floor':'Checked the determinant estimate and the change of lower threshold in both regimes. This review does not repeat the formal checks.',
    'cy19:full':'Reviewed the inverse-stable sets, the formula for the band integral and the clipping term. The arithmetic of the full fibre is a paper argument.',
    'cy19:boxes':'Replayed the score, cost and derivative inequalities by rational arithmetic.',
    'cy19:ranges':'Replayed the successive ratio bounds, including the cutoff for C at least A.',
    'mk19:main':'Regenerated the 4,730 interval rows. Replayed the search on all 14,801,774 signed inputs, with 1,837 powerful values and two primitive hits.',
    's12:main':'Regenerated all ten terminal lists from their final indices by a separate enumeration. Reviewed base 2^52 keys at source level. No second full pair search in this review.',
    's11:main':'Regenerated all 14,606 binary windows and counted 19,107,560,908 input slots including 422 equalities. Compared character and direct tests for both entries below 2^56. This was a subrange check.',
    's11:cone':'Checked the pole charges, the two reverse ratio cutoffs and the directions of rounding.',
    's11:lookup':'Checked the square-times-cube split and the necessity of both root tests. Reviewed the character table with its grouped moduli.',
    'grow:main':'Replayed all five pairs of strict margins and checked the parameters of the reverse estimate.',
    'grow:rad':'Checked the radical bound and the case of an empty exceptional set.',
    'grow:parity':'Replayed the five parity bounds and rounding of the displayed exponents.',
  'hot19:pair':'Reviewed the last two-slot case with derivative loss at least one and checked the two mass formulas.',
  'hot19:bound':'Checked the contributions of the unmeasured branches, including even pole orders and small primes.',
  'tw:arch':'Checked the real and conjugate cases, the absolute product and the use of concavity.',
    'tw:windows':'Reviewed upper budgets and rounding. Regenerated the two interval files and compared them byte for byte.',
    'tw:nine':'Reviewed the product tree method and the need for a final common-factor test. The complete search was not repeated in this review.',
    'tw:three':'Checked all multiplicity partitions through six factors, including the fourth-power case after removing a prime.',
    'tw:charge':'Reviewed the simple-order cost at the two wild primes and the depth at ordinary primes.',
    'tw:law':'Checked the sign of the common excess and the two active cases for the ratio.',
  'tw:main':'Reviewed the power tests, exceptional prime partition and sign treatment at source level. Device runs were not independently repeated in this review.',
  'ap19:main':'Checked the reduced local orders and the exponent used to restore the common factor.',
    'ap19:empty':'Reviewed the prime thresholds and the exact test on a residual of at most two prime factors. Replayed all 5,141,577 candidate pairs before the gcd filter.',
    'ap19:input':'Checked the trace obstruction at three separately from the unreduced argument.',
}
def main():
    a=args();out=a.output;out.mkdir(exist_ok=True,parents=True)
    raw=txt(a.tex)
    src=re.sub(r'(?<!\\)%[^\n]*','',raw)
    aux=txt(a.aux or a.tex.with_suffix('.aux'))
    baseline={row['label']:row for row in csv.DictReader(txt(a.baseline).splitlines(),delimiter='\t')}
    overrides=json.loads(txt(a.overrides)) if a.overrides else {}
    special={k.strip() for k in a.specialized.split(',') if k.strip()}
    if special-{'cyclic','degree12','degree24','degree48'}:raise ValueError('Unknown specialization')
    index={};warnings=[]
    for lab,num,p in re.findall(r'\\newlabel\{([^{}]+)\}\{\{([^{}]*)\}\{([^{}]*)\}',aux):
        if lab in index and index[lab]!=(num,p):warnings.append('Ambiguous label '+lab)
        index[lab]=(num,p)
    sections=[m.start() for m in re.finditer(r'(?m)^\s*\\section\{',src)]
    starts=[0]+[m.end() for m in re.finditer(r'\n',src)]
    ln=lambda n:bisect_right(starts,n)
    rng=lambda m:f'{ln(m.start())}-{ln(m.end()-1)}'
    env='thm|prop|lem|cor|hyp|introtheorem|introcorollary|introproposition|lemma|theorem|corollary|proposition|hypothesis'
    pattern=re.compile(r'\\begin\{('+env+r'|proof)\}(?:\[([^\]]+)\])?(.*?)\\end\{\1\}',re.S)
    cases=[];proofs={};last=None;counter=0
    for m in pattern.finditer(src):
        typ,heading,body=m.groups()
        labs=re.findall(r'\\label\{([^}]+)\}',body)
        if typ=='proof':
            counter+=1
            which=refs(heading or '')
            key=which[0] if which else last
            if not key:warnings.append('Unassigned proof at '+rng(m));continue
            if key in proofs:warnings.append('Duplicate proof for '+key)
            proofs[key]=m;last=None
        else:
            key=labs[0] if labs else 'UNLABELLED-'+str(ln(m.start()))
            if key not in index:warnings.append('Number or page missing for '+key)
            cases.append((key,m));last=key
    result=[]
    labels={x for x,m in cases}
    if len(labels)!=len(cases):warnings.append('Duplicate statement label')
    for k in set(proofs)-labels:warnings.append('Unknown named proof target '+k)
    for k,m in cases:
        typ,heading,body=m.groups()
        old=baseline.get(k,{})
        if not heading:
            heading=clean(re.sub(r'\\label\{[^}]+\}','',body)).split(r'\[')[0][:105]
        num,page=index.get(k,('',''))
        proof=proofs.get(k)
        scope=EXACT.get(k) or old.get('context') or next((v for u,v in SCOPES.items() if k.startswith(u)), 'Read statement and standing inputs in the manuscript')
        if k.startswith('main:') and not old and k not in EXACT:
            tags=set(refs(body))
            if any(i.startswith('tw:') for i in tags):scope='Cyclic and degree 12 comparisons with the stated finite certificates'
            elif any(i.startswith(('sv:','mx:')) for i in tags):scope='Cyclic comparison with finite certificates'
            elif any(i.startswith(('hot19:','ap19:')) for i in tags):scope='Degree 12 comparison with the additional inputs in the proof'
            elif any(i.startswith(('cy19:','as19:')) for i in tags):scope='Specialization of the stated external comparison. See the linked proof'
            elif any(i.startswith('au19:') for i in tags):scope='Degree 24 comparison and finite computation'
        if k.startswith('glob18:') and scope.startswith('Framed comparison') and 'cyclic' in special:
            scope='Cyclic comparison. Uses the framed estimate in the cited theorem and the indicated flags'
        if k.startswith('mx:'):
            if re.search(r'finite|test|congruence|search',str(heading),re.I) and not re.search(r'exclusion|bound|range|reduction',str(heading),re.I):
                scope='Finite computation without a height comparison on the stated input lists'
        if k=='in:cyc' and typ=='hyp':scope='Assumed cyclic comparison'
        if k in ('newco:cyclic','main:b') and 'cyclic' in special:
            scope='Matrix or algebraic statement under the displayed data. Arithmetic transfer uses the derived cyclic comparison'
        ctx=overrides.get(k,{})
        scope=ctx.get('context',scope)
        if proof:loc=rng(proof)
        elif typ in ('hyp','hypothesis'):loc='assumed'
        else:
            links=list(re.findall(r'\\prooflink\{([^}]+)\}',body))
            extra=re.findall(r'\(([^() ]+:[^() ]+)\)',old.get('proof_lines_or_pointer',''))
            links=unique(links+[l for l in extra if l in index])
            loc=' / '.join(index.get(z,('?',))[0]+' ('+z+')' for z in links)
            if k in ('gauss:four','r5:mixthm'):
                cut=src.index(r'Theorem~\ref{'+k+'}.',m.end())
                loc=str(src.count('\n',0,m.end())+2)+'-'+str(src.count('\n',0,cut)+1)+' (proof in subsections)'
            supplemental={
              'integrated:a':['integrated:fifth','integrated:general','integrated:bridge'],
              'integrated:b':['integrated:grid','integrated:four','r12:end'],
              'integrated:c':['integrated:short12:sec','r12:end'],
              'lg13:main':['lg13:section']}
            if k in supplemental:
                loc='proof in subsections '+', '.join(index[t][0]+' ('+t+')' for t in supplemental[k])
            if not loc:warnings.append('Check proof pointer '+k)
        whole=m.group(0)+('\n'+proof.group(0) if proof else '')
        links=[r for r in refs(whole) if r!=k]
        notes=NOTES.get(k,'Source and location mapped. No individual mathematical clearance is inferred.')
        if k.startswith('mx:'):
            notes='A separate list generator reproduced the ten terminal lists from the given endpoints. Reviewed the base 2^52 kernel at source level. The full pair enumeration was not repeated in this review.'
        row=dict(object=num,kind=typ,label=k,section=bisect_right(sections,m.start()),pdf_page=page,opening=clean(heading),source_lines=rng(m),
                 proof_lines_or_pointer=loc,context=scope,cross_references=','.join(links),citations=','.join(cites(whole)),
                 logical_status=status(k,typ,scope,special),proof_record='explicit block located' if proof else ('proof in subsections' if 'proof in subsections' in loc else 'pointer or assumption'),
                 calculations='Check applicable scripts and bounds' if re.search('finite|certificate|comparison',scope,re.I) else 'See argument',
                 internal_dependencies='Explicit occurrences recorded. Standing inputs may also apply.',
                 external_dependencies='Consult sources and assumptions. Citation alone is not verification.',
                 attribution='Direct citation keys indexed. Also see section introductions.',
                 exceptional_cases='See scope and observations. No general certification.',
                 novelty='No absolute priority asserted',observations=notes,source_digest=hashlib.sha256(whole.encode()).hexdigest())
        for name,value in ctx.items():
            if name not in row:raise ValueError(f'Unknown override {k}: {name}')
            row[name]=value
        result.append(row)
    if any(x not in labels for x in overrides):warnings.append('Unmatched override labels '+','.join(set(overrides)-labels))
    save(out/'results.tsv',result,list(result[0])[:11]);save(out/'matrix.tsv',result,list(result[0]))
    report=['# Proof index coverage','',f'Source {a.tex.name}. SHA-256 {hashlib.sha256(a.tex.read_bytes()).hexdigest()}.',
            '',f'Found {len(cases)} statements and {counter} explicit proof blocks. The introductory results use proof pointers. See the statement or section for assumptions in force.',
            '', 'The matrix records direct references, source locations, contextual dependencies and review notes. A recorded proof block does not establish validity. Numerical tests are distinct from analytic comparison assumptions. The index does not infer transitive closure, novelty or independent review.',
            '', 'Specializations marked as derived in the invocation are '+(', '.join(sorted(special)) or 'none')+'. The program does not check these specializations.',
            '', '## Indexing exceptions','']+(['* '+s for s in warnings] or ['No unresolved pointer was detected by the parser.'])
    (out/'coverage.md').write_text('\n'.join(report)+'\n')
    print(f'{len(cases)} statements, {counter} proofs, {len(warnings)} indexing exceptions.')
    for w in warnings:print(w)
    if warnings and a.strict:raise SystemExit(1)
if __name__=='__main__':main()
