# F22 Tyche stream v2 consumer handoff

Product baseline `d22f77b60df44d8be0663625f4f2a87b869f62ed`. The temporary Git rehearsal has been replaced by registry `tyche-core 0.6.0`, released source `976c85affbff0d66e8ade3184ca3d08e4eb31afa` and archive SHA-256 `481e5499c71b60c8255eda9de74309fbb247066e4534d7b89067bec25c011d8e`. See [independent registry receipt](https://github.com/ryancinsight/tyche/actions/runs/47751499471/job/146406492767).

The regression invokes actual Milestone 12 candidate generation; expected values independently evaluated using integer Mix13, named domains, affine permutation, jitter and physical range mapping. Raw words are unchanged when attempt=0. The global stream version must be 2; bounded retries differ elsewhere. Stream 1 is not a compatible replay identifier; retain the historical provider for old runs or explicitly regenerate under stream 2. No change to product physics or production logic.

Registry-dependent candidate `63f387488688f55a2545e90f9549184077ec4757` passed [locked native CI](https://github.com/ryancinsight/CFDrs/actions/runs/47752232273): 1108 + 1102 + 1096 = 3306 passing sharded tests; independent acoustic-tier fixture executed in shard 2. The lock was accepted by native locked CI. This documentation update requires fresh exact-head checks before merging; no product publication is implied.
