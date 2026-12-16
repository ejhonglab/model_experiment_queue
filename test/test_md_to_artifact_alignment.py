"""reports/md_to_artifact.py's table alignment: a column whose cells are mostly numbers is right-aligned, numbers in
italics or bold (a table's marks for a change beyond a bar) included, and a column of words stays left-aligned."""
import re

from reports import md_to_artifact as M


def test_emphasized_numbers_count_as_numbers(tmp_path):
    md = '\n'.join([
        '# Page', '',
        '| model | stage error | change | class |',
        '|---|---:|---:|---|',
        '| the family | 1.049 | – | – |',
        '| arm one | *1.022* | −0.027 | moves strength |',
        '| arm two | **1.113** | +0.064 | costs |',
        '| arm three | *1.007* | −0.042 | *moves* strength |',
    ])
    page = M.convert_markdown(md, tmp_path)
    head = re.search(r'<tr class="head">(.*?)</tr>', page).group(1)
    assert re.findall(r'<th class="(\w+)">', head) == ['txt', 'num', 'num', 'txt']
    assert '<td class="num"><i>1.022</i></td>' in page and '<td class="num"><b>1.113</b></td>' in page
    assert '<td class="txt"><i>moves</i> strength</td>' in page
