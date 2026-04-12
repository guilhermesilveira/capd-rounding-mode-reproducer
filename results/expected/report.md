# exp016c summary

- Trigger row: `raw-p36-00002` (period 36)
- Candidate victim row: `raw-p36-02592` (period 36)
- Pure refine scan on victim: FE_TONEAREST=OK, FE_UPWARD=NT_FAIL
- Monolithic pair base victim: refine=NT_FAIL (round_before_row=FE_UPWARD)
- Monolithic pair reset victim: refine=OK (round_before_row=FE_TONEAREST)
- Pair claim holds: True
- Pure rounding scan claim holds: True
- CAPD rounding claim holds: True

## AB vs BA context
- ('36', '0.33885254974898099', '0.25511262973612908'): AB=NT_FAIL (round FE_TONEAREST), BA=NT_FAIL (round FE_UPWARD)
- ('36', '0.44735040625712536', '0.11778636772359154'): AB=OK (round FE_TONEAREST), BA=OK (round FE_TONEAREST)

## BB context
- OK|CERTIFIED: 2
