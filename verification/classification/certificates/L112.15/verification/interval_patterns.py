"""Recognize scope and checkpoint records in the fixed L112.15 logs."""
import re

SCOPE = re.compile(
    rb'^Exact tagged scope ([01]) ([12]) ([567]) ([567]) (\d+) (\d+) input SHA-256 '
    rb'([0-9a-f]{64}) ([0-9a-f]{64}) complete sources (True|False) (True|False)'
    rb'(?: row slices ([^\n]*))?$',re.M)
BUCKET = re.compile(
    rb'^Completed signed residue bucket (\d+) of 24389 compatible pairs (\d+)'
    rb'(?: tested pairs (\d+))? seconds [\d.]+$',re.M)
COVER = re.compile(rb'^Odd-center permitted source orbits [\d ]+of \d+ cover SHA-256 ([0-9a-f]{64}) '
                   rb'syndrome SHA-256 ([0-9a-f]{64})$',re.M)
