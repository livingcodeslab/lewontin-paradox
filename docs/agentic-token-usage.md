# Agentic session trace inventory and token usage

Snapshot: `2026-12-17T04:22:56Z`

This report counts explicit provider `usage` records in pi session JSONL traces. Prompt and tool-call counts inspect only message roles and `toolCall` names in canonical session files; no prompt or message text is emitted. Canonical sessions and subagent transcript mirrors are deduplicated by `responseId` for token counts; rows with zero reported tokens are ignored. `reasoning` is reported as logged and is not added to `totalTokens`.

- Assistant responses: **13,553**
- Session files with usage: **209**
- Date range: **2026-07-03T14:50:32.627Z** to **2026-12-17T04:22:54.368Z**
- Total tokens: **4,236,069,693**
- Input: **44,804,180**; output: **14,519,018**; cache read: **4,139,948,927**; cache write: **36,797,568**
- Reasoning (as logged): **8,340,759**
- Recorded provider cost: **$70.34**

## Conversation and tool activity

Main-session user prompts count operator messages in top-level sessions; subagent task prompts count user-role messages in child sessions. Tool calls count assistant `toolCall` records across canonical sessions.

| Measure | Count |
|---|---:|
| Main-session user prompts | 648 |
| Subagent task prompts | 230 |
| Total user-role messages | 878 |
| Assistant responses with positive usage | 13,553 |
| Tool calls | 15,330 |

| Tool | Calls |
|---|---:|
| `bash` | 9,229 |
| `read` | 1,687 |
| `grep` | 812 |
| `web_search` | 684 |
| `fetch_content` | 623 |
| `edit` | 594 |
| `get_search_content` | 494 |
| `write` | 346 |
| `agent_comms` | 229 |
| `process` | 216 |
| `subagent` | 154 |
| `ls` | 95 |
| `source_check` | 78 |
| `find` | 49 |
| `contact_supervisor` | 17 |
| `watchdog_diff` | 4 |
| `agent_browser` | 3 |
| `subagent_supervisor` | 3 |
| `ffgrep` | 3 |
| `wg_add` | 2 |
| `wg_show` | 2 |
| `wg_ready` | 1 |
| `fffind` | 1 |
| `convert_document` | 1 |
| `bg_wait` | 1 |
| `code_search` | 1 |
| `wg_msg_send` | 1 |

## By model

| Provider | Model | Calls | Sessions | Tool calls | Input | Output | Cache read | Cache write | Reasoning | Total tokens | Share |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| lunaroute | `deepseek-4.1-flash-1214` | 3,311 | 29 | 3,518 | 207,332 | 3,809,669 | 1,465,990,144 | 4,630,144 | 2,816,817 | 1,474,637,289 | 34.81% |
| lunaroute | `ergo` | 2,895 | 17 | 3,129 | 7,989,223 | 2,872,655 | 1,268,033,659 | 0 | 1,263,824 | 1,278,895,537 | 30.19% |
| lunaroute | `deepseek-4.1-flash` | 3,600 | 74 | 4,477 | 1,474,885 | 3,508,177 | 765,883,775 | 32,057,216 | 1,812,565 | 802,924,053 | 18.95% |
| lunaroute | `glm-5.3` | 2,429 | 25 | 2,417 | 16,146,108 | 2,658,463 | 511,486,336 | 0 | 1,718,888 | 530,290,907 | 12.52% |
| openrouter | `z-ai/glm-5.2` | 249 | 1 | 244 | 10,705,606 | 412,205 | 62,013,752 | 0 | 0 | 73,131,563 | 1.73% |
| openai-codex | `gpt-6.3-astra` | 336 | 13 | 582 | 1,281,825 | 363,105 | 30,757,384 | 0 | 176,714 | 32,402,314 | 0.76% |
| openai-codex | `gpt-6.2-sol` | 173 | 9 | 339 | 684,823 | 243,507 | 10,845,023 | 0 | 149,867 | 11,773,353 | 0.28% |
| lunaroute | `glm-5.2-nvfp4` | 111 | 1 | 103 | 187,019 | 104,523 | 7,267,712 | 0 | 0 | 7,559,254 | 0.18% |
| lunaroute | `glm-5.3-flash` | 83 | 2 | 86 | 165,324 | 68,714 | 4,946,944 | 0 | 40,437 | 5,180,982 | 0.12% |
| lunaroute | `muse-spark-open` | 20 | 3 | 20 | 407,513 | 24,985 | 3,571,238 | 0 | 0 | 4,003,736 | 0.09% |
| openai-codex | `gpt-6.2-astra` | 82 | 2 | 145 | 231,786 | 12,178 | 3,652,480 | 0 | 1,123 | 3,896,444 | 0.09% |
| openrouter | `qwen/qwen3.6-35b-a3b` | 60 | 1 | 72 | 3,698,035 | 23,038 | 0 | 0 | 4,937 | 3,721,073 | 0.09% |
| lunaroute | `inkling-2-small` | 119 | 32 | 102 | 290,019 | 383,023 | 2,389,504 | 0 | 345,447 | 3,062,546 | 0.07% |
| openrouter | `nvidia/nemotron-3-ultra-550b-a55b:free` | 35 | 1 | 44 | 1,061,334 | 11,082 | 1,723,392 | 0 | 1,137 | 2,795,808 | 0.07% |
| lunaroute | `glm-5.3-vision` | 30 | 6 | 33 | 105,278 | 10,980 | 791,104 | 0 | 1,474 | 907,362 | 0.02% |
| openai-codex | `gpt-5.6-sol` | 18 | 2 | 18 | 167,936 | 12,584 | 484,352 | 0 | 7,529 | 664,872 | 0.02% |
| lunaroute | `deepseek-4.1-flash-1214-background` | 2 | 1 | 1 | 134 | 130 | 112,128 | 110,208 | 0 | 222,600 | 0.01% |

## Grouped by model family

| Model | Calls | Sessions | Tool calls | Total tokens | Share |
|---|---:|---:|---:|---:|---:|
| DeepSeek-V4.1-Flash | 6,913 | 102 | 7,996 | 2,277,783,942 | 53.77% |
| Amazon Ergo | 2,895 | 17 | 3,129 | 1,278,895,537 | 30.19% |
| GLM-5.3 family | 2,542 | 32 | 2,536 | 536,379,251 | 12.66% |
| GLM-5.2 family | 360 | 1 | 347 | 80,690,817 | 1.90% |
| GPT-6.3 Astra | 336 | 13 | 582 | 32,402,314 | 0.76% |
| GPT-6.2 Sol | 173 | 9 | 339 | 11,773,353 | 0.28% |
| Muse-Spark-Open | 20 | 3 | 20 | 4,003,736 | 0.09% |
| GPT-6.2 Astra | 82 | 2 | 145 | 3,896,444 | 0.09% |
| qwen/qwen3.6-35b-a3b | 60 | 1 | 72 | 3,721,073 | 0.09% |
| inkling-2-small | 119 | 32 | 102 | 3,062,546 | 0.07% |
| nvidia/nemotron-3-ultra-550b-a55b:free | 35 | 1 | 44 | 2,795,808 | 0.07% |
| gpt-5.6-sol | 18 | 2 | 18 | 664,872 | 0.02% |

Notes: provider/model labels are exact session metadata. Sessions may switch models, so per-model session counts are not additive. The snapshot includes the local Lewontin pi session directory and the two Lewontin session directories copied from `erik@puppost`.
