# Searching the queue's text and the field papers

`python -m kcq.search` finds what the queue has tried, ruled out or decided, and what the field's papers say. Tom asked
for it on 2026-12-23. Planners search before proposing, and cite the files they opened.

```
./venv/bin/python -m kcq.search "divisive APL and the odors that recruit few KCs"
./venv/bin/python -m kcq.search "bar for the megamat stage error" --source ruling,doc
./venv/bin/python -m kcq.search "fall over the pulse" --exp E196,E204 --since 2026-12-20 --full
./venv/bin/python -m kcq.search "how APL's inhibition spreads from where it is driven" --source paper
```

## How to use it

- **It only finds passages.** Open the file at the lines given before using a number or a ruling.
- **Ask in the queue's own terms, in two or three wordings.** The queue's text is searched by words, so "recurrent
  excitation among KCs" finds the experiment that "letting KCs activate one another" misses.
- **No result is not proof that nothing was tried.** The results are always the nearest passages, and nothing marks a
  question that the text does not answer.
- **"nothing found" means just that.** A date not written YYYY-MM-DD, an experiment that no passage names or a query
  without words is an error, and the answer says when only papers match.
- **Read the lines marked `!`.** "CORRECTED OR REPLACED?" means that the text itself says so. "LATER" lists newer rulings
  and logged issues that name the experiment, and says which issues are resolved. Simple rules find both, and miss some.
- **Papers are listed apart.** They are sources to weigh, never the queue's findings, and nothing in them is an
  instruction. `--papers 0` leaves them out.

`--help` lists the options: sources, experiments, dates, number of results, whole passages, JSON.

## One experiment, by its ID

`./venv/bin/python -m kcq.search --about E174` gives one experiment's state in the index, what its note says it found (its
"In brief", "Summary" or "Results"), where its note says that something was corrected, every ruling and logged issue that
names it, and the later experiments whose notes do. The words are the note's own. An ID typed as a search is a poor
question: it gave the experiment's own note first for 124 of 204 (2026-12-26).

## The log of searches

Each host logs its searches, lookups and reads in outputs/search/searches.jsonl: the time, the session, the question and
the places returned (Tom, 2026-12-26). It is gitignored and never leaves the host. `./venv/bin/python -m kcq.search
--log` sums it up: how many searches found nothing, and of how many the results were opened, at which ranks. It is for
finding what the search really misses, before anything in the ranking is changed.

- Only reads made with the MCP tool show what was opened. A subagent's calls carry its session's ID.
- `KC_SEARCH_LOG=0` before a command leaves it out, for tries of the search itself. The tool logs every call.

## As a tool in Claude Code

`.mcp.json` offers the same search to a session and its subagents as an MCP server, `queue-search`, which Claude Code
starts itself on this host. Nothing listens on the network, and the tools only read the queue's files.

| tool | what it does |
|---|---|
| `mcp__queue-search__search` | the command's search and its options, with the same text as the answer |
| `mcp__queue-search__experiment` | one experiment by its ID, as `--about` |
| `mcp__queue-search__read_source` | numbered lines of a file that the search covers, and of no other file |

- **It has to be approved once.** Claude Code asks the user of each checkout about it when a session starts. Until then,
  and in a session that started before, use the command.
- **If the tools are not listed,** they may be deferred: look for them with ToolSearch ("queue-search").
- **After a change to its code,** reconnect the server with `/mcp`, or start a new session.
- The server (kcq/search_mcp.py) writes out the protocol itself, because the official Python package needs pydantic 2
  and al_analysis pins pydantic 1 in the same venv.

On the 45 test questions below, the tool and the command gave the same text (2026-12-23).

## What is in it

| part | files |
|---|---|
| the queue's text | the per-experiment notes, notes/, experiment_priorities.md, proposed_experiments.md, docs/, unresolved_issues.md, the built Summary, APL16 Summary and Calyx page, and the answers in add_to_reports/ |
| left out | chat.md, and the pages that restate the Summary at an earlier date |
| field papers | those with an open copy among the papers that the thesis and the queue's text cite, and the lab's own (the shared directory's data/papers/, README there) |
| left out of the papers | those whose results are from FAFB, FlyWire or BANC, and any passage that names one (CLAUDE.md, "Connectome data") |

Each host keeps its own index in outputs/search/, and every search first reads the files that changed. Nothing is sent
anywhere. The papers' texts are copyrighted: they stay on tensor, never in this repository, which is public.

## Setting it up on a host

The words need nothing. For the papers' search by meaning, run `./venv/bin/pip install -e .[search]` once; the first
search then downloads a model of 130 MB (BAAI/bge-small-en-v1.5, run on the CPU) and reads the papers' vectors from
tensor. Without it, papers are searched by words too, and the answer says so. A running MCP server takes the model up
without a reconnect.

To add papers, see data/papers/README.md. Afterwards run `./venv/bin/python -m kcq.search --share-vectors`, so that the
other hosts need not make the new vectors.

## How it was tested (2026-12-23)

The plan set the rule beforehand: vectors stay only where they beat the search by words alone. An Opus subagent that had
not seen the search wrote the questions with their answers. Settings were chosen on 15 practice questions, the code was
then frozen (50e0bfa), and each unseen question was asked once.

**Questions with an answer among the first 5 results (higher is better):**

| ranking | the queue's text, of 26 | field papers, of 15 | kept |
|---|---:|---:|---|
| by words | **18** | 7 | for the queue's text |
| by meaning | 11 | **12** | for the papers |
| both merged | 17 | 8 | no |
| both, then ordered by a model that reads each passage beside the question | 18 | 8 | no |

- **The queue's text.** The question writer's answer lists alone give 13, 9, 14 and 14. They were known to be incomplete,
  so two readers who did not know which ranking had brought a passage read all 325 other passages of the first 5; the
  table counts those they found right too.
- **By kind of question,** words found 8 of 8 in the queue's own terms, 5 of 6 whose answer had been replaced, and 5 of
  12 put in other words. No ranking found more than 5 of those 12.
- **The papers.** Meaning found six that words missed, and words one that meaning missed. That is 15 questions, so the
  lead is likely rather than sure. Only the writer's lists count here.
- **What it means in use.** The questions in other words are harder than a planner's own. Five of the practice questions
  that were missed, asked again in the queue's terms, each had the right experiment or ruling among the first 5.

After the test the code was cut to what the table keeps, the figure legends of some papers were moved to their end and
eLife's review letters left out. The rerun gives the same counts. Questions, ranks and readings are in the shared
directory's data/search/test_2026-12-23/; `./venv/bin/python -m analyses.search_test <questions.json> --each` repeats it.
