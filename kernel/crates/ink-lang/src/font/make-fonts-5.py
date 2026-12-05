# Crafted fonts for a pair's kerning (glyph-metrics' kern) in either
# direction: a, b, Hebrew alef, bet and gimel (U+05D0..U+05D2), each a
# 500-unit box advancing 600. kern-gpos kerns a b by -50, and in GPOS's
# two right-to-left forms closes alef bet by 100 (alef moved toward bet:
# its placement and advance -100) and alef gimel by 70 (gimel's advance
# -70); bet alef is not kerned. kern-legacy kerns a b by -60 and alef bet
# by -80 in a `kern` table, which the shaper splits across the pair.
# Written to testdata/.
# test: not rerun (needs fontTools)
#   uv run --with fonttools python3 make-fonts-5.py
from pathlib import Path
from fontTools.fontBuilder import FontBuilder
from fontTools.pens.ttGlyphPen import TTGlyphPen
from fontTools.feaLib.builder import addOpenTypeFeaturesFromString
from fontTools.ttLib import newTable
from fontTools.ttLib.tables._k_e_r_n import KernTable_format_0
out=Path(__file__).parent / 'testdata'
def build(name):
 fb=FontBuilder(1000,isTTF=True);names=['.notdef','a','b','alef','bet','gimel']
 fb.setupGlyphOrder(names);fb.setupCharacterMap({97:'a',98:'b',0x5d0:'alef',0x5d1:'bet',0x5d2:'gimel'})
 gs={}
 for n in names:
  p=TTGlyphPen(None)
  p.moveTo((0,0));p.lineTo((500,0));p.lineTo((500,500));p.lineTo((0,500));p.closePath();gs[n]=p.glyph()
 fb.setupGlyf(gs);fb.setupHorizontalMetrics({n:(600,0) for n in names});fb.setupHorizontalHeader(ascent=1000,descent=-500)
 fb.setupOS2(sTypoAscender=1000,sTypoDescender=-500,sCapHeight=500)
 fb.setupNameTable({'familyName':'Kern5','styleName':'Regular','uniqueFontIdentifier':name,'fullName':name,'psName':name});fb.setupPost();fb.setupMaxp()
 return fb.font

f=build('kern-gpos')
addOpenTypeFeaturesFromString(f,'languagesystem DFLT dflt; languagesystem latn dflt; languagesystem hebr dflt; feature kern { pos a b -50; pos alef <-100 0 -100 0> bet <0 0 0 0>; pos alef <0 0 0 0> gimel <0 0 -70 0>; } kern;')
f.save(out/'kern-gpos.ttf')

f=build('kern-legacy')
k=newTable('kern');k.version=0;t=KernTable_format_0();t.version=0;t.format=0;t.coverage=1;t.tupleIndex=None
t.kernTable={('a','b'):-60,('alef','bet'):-80};k.kernTables=[t];f['kern']=k
f.save(out/'kern-legacy.ttf')
