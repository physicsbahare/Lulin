"""Execute a real IRAF imgets task through PyRAF against a scratch product."""
import pyraf
from pyraf import iraf
print('PyRAF', pyraf.__version__)
iraf.noao(_doprint=0)
iraf.onedspec(_doprint=0)
for target in ('g191','yz'):
    iraf.imgets(f'{target}_science','REFSPEC1',Stdout=1)
    value = iraf.imgets.value
    assert value == f'{target}_arc', value
    print(f'{target}_science REFSPEC1={value}')
print('PYRAF VERIFIED')
