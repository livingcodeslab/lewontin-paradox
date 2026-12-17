# Agentic session trace inventory and token usage

Snapshot: `2026-12-17T04:09:40Z`

This report counts explicit provider `usage` records in pi session JSONL traces. It reads no prompt or message content. Canonical sessions and subagent transcript mirrors are deduplicated by `responseId`; rows with zero reported tokens are ignored. `reasoning` is reported as logged and is not added to `totalTokens`.

- Assistant responses: **12,830**
- Session files with usage: **202**
- Date range: **2026-11-16T17:29:31.530Z** to **2026-12-17T04:09:39.448Z**
- Total tokens: **4,104,024,620**
- Input: **28,864,914**; output: **13,812,721**; cache read: **4,024,995,113**; cache write: **36,351,872**
- Reasoning (as logged): **8,228,142**
- Recorded provider cost: **$45.77**

## By model

| Provider | Model | Calls | Sessions | Input | Output | Cache read | Cache write | Reasoning | Total tokens | Share |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| lunaroute | `deepseek-4.1-flash-1214` | 3,110 | 28 | 195,490 | 3,685,798 | 1,423,595,264 | 4,326,528 | 2,728,226 | 1,431,803,080 | 34.89% |
| lunaroute | `ergo` | 2,887 | 16 | 7,978,492 | 2,869,713 | 1,267,950,941 | 0 | 1,261,337 | 1,278,799,146 | 31.16% |
| lunaroute | `deepseek-4.1-flash` | 3,579 | 73 | 1,473,606 | 3,498,693 | 765,527,679 | 32,025,344 | 1,807,281 | 802,525,322 | 19.55% |
| lunaroute | `glm-5.3` | 2,429 | 25 | 16,146,108 | 2,658,463 | 511,486,336 | 0 | 1,718,888 | 530,290,907 | 12.92% |
| openai-codex | `gpt-6.3-astra` | 336 | 13 | 1,281,825 | 363,105 | 30,757,384 | 0 | 176,714 | 32,402,314 | 0.79% |
| openai-codex | `gpt-6.2-sol` | 173 | 9 | 684,823 | 243,507 | 10,845,023 | 0 | 149,867 | 11,773,353 | 0.29% |
| lunaroute | `glm-5.3-flash` | 83 | 2 | 165,324 | 68,714 | 4,946,944 | 0 | 40,437 | 5,180,982 | 0.13% |
| lunaroute | `muse-spark-open` | 20 | 3 | 407,513 | 24,985 | 3,571,238 | 0 | 0 | 4,003,736 | 0.10% |
| openai-codex | `gpt-6.2-astra` | 82 | 2 | 231,786 | 12,178 | 3,652,480 | 0 | 1,123 | 3,896,444 | 0.09% |
| lunaroute | `inkling-2-small` | 101 | 31 | 194,669 | 376,585 | 1,870,720 | 0 | 342,795 | 2,441,974 | 0.06% |
| lunaroute | `glm-5.3-vision` | 30 | 6 | 105,278 | 10,980 | 791,104 | 0 | 1,474 | 907,362 | 0.02% |

## Grouped by model family

| Model | Calls | Sessions | Total tokens | Share |
|---|---:|---:|---:|---:|
| DeepSeek-V4.1-Flash | 6,689 | 100 | 2,234,328,402 | 54.44% |
| Amazon Ergo | 2,887 | 16 | 1,278,799,146 | 31.16% |
| GLM-5.3 family | 2,542 | 32 | 536,379,251 | 13.07% |
| GPT-6.3 Astra | 336 | 13 | 32,402,314 | 0.79% |
| GPT-6.2 Sol | 173 | 9 | 11,773,353 | 0.29% |
| Muse-Spark-Open | 20 | 3 | 4,003,736 | 0.10% |
| GPT-6.2 Astra | 82 | 2 | 3,896,444 | 0.09% |
| inkling-2-small | 101 | 31 | 2,441,974 | 0.06% |

Notes: provider/model labels are exact session metadata. Sessions may switch models, so per-model session counts are not additive. The snapshot includes the local Lewontin pi session directory only. Remote `erik@puppost` sessions were not reachable with the available SSH credentials at export time.
