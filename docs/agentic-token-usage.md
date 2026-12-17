# Agentic session trace inventory and token usage

Snapshot: `2026-12-17T04:19:41Z`

This report counts explicit provider `usage` records in pi session JSONL traces. It reads no prompt or message content. Canonical sessions and subagent transcript mirrors are deduplicated by `responseId`; rows with zero reported tokens are ignored. `reasoning` is reported as logged and is not added to `totalTokens`.

- Assistant responses: **13,543**
- Session files with usage: **209**
- Date range: **2026-07-03T14:50:32.627Z** to **2026-12-17T04:19:39.984Z**
- Total tokens: **4,225,896,699**
- Input: **44,803,663**; output: **14,501,805**; cache read: **4,129,802,751**; cache write: **36,788,480**
- Reasoning (as logged): **8,329,955**
- Recorded provider cost: **$70.34**

## By model

| Provider | Model | Calls | Sessions | Input | Output | Cache read | Cache write | Reasoning | Total tokens | Share |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| lunaroute | `deepseek-4.1-flash-1214` | 3,301 | 29 | 206,815 | 3,792,456 | 1,455,843,968 | 4,621,056 | 2,806,013 | 1,464,464,295 | 34.65% |
| lunaroute | `ergo` | 2,895 | 17 | 7,989,223 | 2,872,655 | 1,268,033,659 | 0 | 1,263,824 | 1,278,895,537 | 30.26% |
| lunaroute | `deepseek-4.1-flash` | 3,600 | 74 | 1,474,885 | 3,508,177 | 765,883,775 | 32,057,216 | 1,812,565 | 802,924,053 | 19.00% |
| lunaroute | `glm-5.3` | 2,429 | 25 | 16,146,108 | 2,658,463 | 511,486,336 | 0 | 1,718,888 | 530,290,907 | 12.55% |
| openrouter | `z-ai/glm-5.2` | 249 | 1 | 10,705,606 | 412,205 | 62,013,752 | 0 | 0 | 73,131,563 | 1.73% |
| openai-codex | `gpt-6.3-astra` | 336 | 13 | 1,281,825 | 363,105 | 30,757,384 | 0 | 176,714 | 32,402,314 | 0.77% |
| openai-codex | `gpt-6.2-sol` | 173 | 9 | 684,823 | 243,507 | 10,845,023 | 0 | 149,867 | 11,773,353 | 0.28% |
| lunaroute | `glm-5.2-nvfp4` | 111 | 1 | 187,019 | 104,523 | 7,267,712 | 0 | 0 | 7,559,254 | 0.18% |
| lunaroute | `glm-5.3-flash` | 83 | 2 | 165,324 | 68,714 | 4,946,944 | 0 | 40,437 | 5,180,982 | 0.12% |
| lunaroute | `muse-spark-open` | 20 | 3 | 407,513 | 24,985 | 3,571,238 | 0 | 0 | 4,003,736 | 0.09% |
| openai-codex | `gpt-6.2-astra` | 82 | 2 | 231,786 | 12,178 | 3,652,480 | 0 | 1,123 | 3,896,444 | 0.09% |
| openrouter | `qwen/qwen3.6-35b-a3b` | 60 | 1 | 3,698,035 | 23,038 | 0 | 0 | 4,937 | 3,721,073 | 0.09% |
| lunaroute | `inkling-2-small` | 119 | 32 | 290,019 | 383,023 | 2,389,504 | 0 | 345,447 | 3,062,546 | 0.07% |
| openrouter | `nvidia/nemotron-3-ultra-550b-a55b:free` | 35 | 1 | 1,061,334 | 11,082 | 1,723,392 | 0 | 1,137 | 2,795,808 | 0.07% |
| lunaroute | `glm-5.3-vision` | 30 | 6 | 105,278 | 10,980 | 791,104 | 0 | 1,474 | 907,362 | 0.02% |
| openai-codex | `gpt-5.6-sol` | 18 | 2 | 167,936 | 12,584 | 484,352 | 0 | 7,529 | 664,872 | 0.02% |
| lunaroute | `deepseek-4.1-flash-1214-background` | 2 | 1 | 134 | 130 | 112,128 | 110,208 | 0 | 222,600 | 0.01% |

## Grouped by model family

| Model | Calls | Sessions | Total tokens | Share |
|---|---:|---:|---:|---:|
| DeepSeek-V4.1-Flash | 6,903 | 102 | 2,267,610,948 | 53.66% |
| Amazon Ergo | 2,895 | 17 | 1,278,895,537 | 30.26% |
| GLM-5.3 family | 2,542 | 32 | 536,379,251 | 12.69% |
| GLM-5.2 family | 360 | 1 | 80,690,817 | 1.91% |
| GPT-6.3 Astra | 336 | 13 | 32,402,314 | 0.77% |
| GPT-6.2 Sol | 173 | 9 | 11,773,353 | 0.28% |
| Muse-Spark-Open | 20 | 3 | 4,003,736 | 0.09% |
| GPT-6.2 Astra | 82 | 2 | 3,896,444 | 0.09% |
| qwen/qwen3.6-35b-a3b | 60 | 1 | 3,721,073 | 0.09% |
| inkling-2-small | 119 | 32 | 3,062,546 | 0.07% |
| nvidia/nemotron-3-ultra-550b-a55b:free | 35 | 1 | 2,795,808 | 0.07% |
| gpt-5.6-sol | 18 | 2 | 664,872 | 0.02% |

Notes: provider/model labels are exact session metadata. Sessions may switch models, so per-model session counts are not additive. The snapshot includes the local Lewontin pi session directory and the two Lewontin session directories copied from `erik@puppost`.
