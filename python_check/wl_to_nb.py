import re
src = open('/workspace/shor/shor.wl').read().split('\n')
cells = []; i = 0; code = []
def esc(t): return t.replace('\\', '\\\\').replace('"', '\\"')
def flush():
    global code
    txt = '\n'.join(code).strip('\n')
    for chunk in re.split(r'\n\s*\n', txt):
        if chunk.strip(): cells.append(f'Cell["{esc(chunk)}", "Input"]')
    code = []
while i < len(src):
    m = re.match(r'\(\* ::(\w+):: \*\)$', src[i])
    if m:
        style = m.group(1); i += 1
        if style == 'Package': continue
        flush(); txt = []
        while i < len(src) and src[i].startswith('(*') and src[i].endswith('*)'):
            txt.append(src[i][2:-2]); i += 1
        cells.append(f'Cell["{esc(chr(10).join(txt))}", "{style}"]')
        continue
    code.append(src[i]); i += 1
flush()
nb = 'Notebook[{\n' + ',\n'.join(cells) + '\n}, StyleDefinitions -> "Default.nb"]\n'
open('/workspace/shor/shor.nb', 'w').write(nb); print(len(cells), 'cells')
