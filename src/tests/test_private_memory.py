"""OPS.366: what a unit holds that nothing outside it maps (`memorygate.private_mb`) reads the same whether the unit runs beside none or three sibling units forked from one template;
the figure the gate sums (`memorygate.held_mb`, the proportional size) divides the template's pages among the siblings and so does not."""
import os
import signal
import time

import pytest

from planetgen.queue import memorygate

TEMPLATE_MB = 120
OWN_MB = 40


def _touch(megabytes):
    block = bytearray(megabytes * 1024 * 1024)
    for at in range(0, len(block), 4096):
        block[at] = 1
    return block


def _siblings(count):
    """Forks `count` units from this process (the template), each touching its own `OWN_MB`, and returns (their pids, the pipe each waits on)."""
    pids, gates = [], []
    for _ in range(count):
        read, write = os.pipe()
        pid = os.fork()
        if pid == 0:
            os.close(write)
            _own = _touch(OWN_MB)
            os.read(read, 1)
            os._exit(0)
        os.close(read)
        pids.append(pid)
        gates.append(write)
    time.sleep(1.5)
    return pids, gates


def _let_go(pids, gates):
    for write in gates:
        os.close(write)
    for pid in pids:
        os.waitpid(pid, 0)


def _measure(count):
    template = _touch(TEMPLATE_MB)         # the pages every sibling shares with the template, written before the fork
    pids, gates = _siblings(count)
    try:
        return memorygate.private_mb(pids[0]), memorygate.held_mb(pids[0]), len(template)
    finally:
        _let_go(pids, gates)


@pytest.mark.skipif(not hasattr(os, "fork"), reason="needs fork")
def test_a_unit_learns_the_same_private_size_alone_and_beside_three_siblings():
    alone_private, alone_held, _ = _measure(1)
    four_private, four_held, _ = _measure(4)
    assert OWN_MB * 0.8 <= alone_private <= OWN_MB * 1.6          # its own pages and a little interpreter, not the template's
    assert abs(alone_private - four_private) < 8.0               # the same unit reads the same size beside three others
    assert alone_held > four_held + 20.0                         # the proportional size is what changes with the siblings (the template's share), which is why it is not what is learned


def test_a_process_that_is_gone_holds_nothing_private():
    pid = os.fork()
    if pid == 0:
        os._exit(0)
    os.waitpid(pid, 0)
    assert memorygate.private_mb(pid) == 0.0
