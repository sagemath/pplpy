"""The installed package includes the source named by Cython tracebacks."""

from importlib.resources import files
from pathlib import PurePosixPath

import pytest

from ppl import Linear_Expression


def test_cython_traceback_source():
    with pytest.raises(ValueError, match="Cannot initialize with more than 2 arguments") as exc:
        Linear_Expression(1, 2, 3)

    traceback = exc.value.__traceback__
    while traceback is not None:
        frame = traceback.tb_frame
        if frame.f_globals.get('__name__') == 'ppl.linear_algebra':
            filename = PurePosixPath(frame.f_code.co_filename.replace('\\', '/'))
            assert filename.parts[0] == 'ppl'
            source = files('ppl').joinpath(*filename.parts[1:]).read_text(encoding='utf-8')
            assert source.splitlines()[traceback.tb_lineno - 1].strip().startswith('raise ValueError(')
            break
        traceback = traceback.tb_next
    else:
        pytest.fail('the exception has no Cython traceback frame')
