import argparse

import pytest

from cli import cmd_analyze


@pytest.mark.parametrize('sequence', ['', 'ATGX', '   '])
def test_invalid_raw_sequence_exits(sequence, capsys):
    args = argparse.Namespace(sequence=sequence, fasta=None, report=False, output=None)
    with pytest.raises(SystemExit) as exc:
        cmd_analyze(args)
    assert exc.value.code == 1
    assert 'Invalid DNA sequence' in capsys.readouterr().err
