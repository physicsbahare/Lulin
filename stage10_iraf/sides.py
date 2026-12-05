"""Make explicit spatially-offset IRAF aperture references for lamp extraction."""
import re
from pathlib import Path

work = Path(__file__).resolve().parent/'scratch'
for target in ('g191','yz'):
    original = (work/'database'/f'ap{target}').read_text()
    for label, offset in [('lo', -100), ('hi', 100)]:
        name = f'{target}_{label}'
        result = re.sub(rf'\b{target}\b', name, original)
        result = re.sub(r'(^begin\s+aperture\s+\S+\s+\d+\s+[\d.]+\s+|^\s*center\s+[\d.]+\s+)([\d.]+)$',
                        lambda match: match[1]+f'{float(match[2])+offset:.5f}', result, flags=re.M)
        result = re.sub(r'(^\s+low\s+-999\.\s+)-12\.', r'\g<1>-20.', result, flags=re.M)
        result = re.sub(r'(^\s+high\s+2008\.\s+)12\.', r'\g<1>20.', result, flags=re.M)
        (work/'database'/f'ap{name}').write_text(result)
