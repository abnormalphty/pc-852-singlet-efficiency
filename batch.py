"""Optional parallel evaluation of independent polynomial branches.

No worker combines intervals. Replies are combined in file order by the
same parent code as on a serial run. Default verification stays serial.
"""
from contextlib import redirect_stdout
from io import StringIO


def _setup(box_program, direct_products):
    import bernstein, joint
    bernstein.BOX_PROGRAM=box_program
    joint.DIRECT_PRODUCTS=direct_products


def _collect(task):
    function, args=task
    with redirect_stdout(StringIO()) as log:
        value=function(*args)
    return value, log.getvalue()


def branches(function, jobs, args):
    if jobs == 1:
        for a in args:
            yield function(*a)
        return
    from multiprocessing import get_context
    from concurrent.futures import ProcessPoolExecutor
    import bernstein, joint
    with ProcessPoolExecutor(max_workers=jobs, mp_context=get_context('spawn'),
            initializer=_setup, initargs=(bernstein.BOX_PROGRAM,joint.DIRECT_PRODUCTS)) as pool:
        for value,log in pool.map(_collect, ((function,a) for a in args)):
            print(log,end='',flush=True)
            yield value
