---
status: accepted
date: 2026-10-21
---

# When an extra kinase has several bridge paths, the SIGNOR score of the weaker edge decides; evidence tiers only break ties

The order is:
1. a bridge already in the network;
2. the higher SIGNOR score of the path's weaker edge;
3. the stronger edge's score;
4. the weaker edge's tier, then the stronger edge's tier;
5. alphabetical.

Score comes before tier on purpose, because it isn't clear whether "indirect up/down" is better evidence than "direct, unknown sign". In the comparison, 91% of chosen paths had a direct up/down weaker edge anyway, and only 4% an unknown-sign one. To be revisited after reviewing real networks.

## Considered options

- **Sum of the two edge scores** (rejected): a strong edge could mask a weak one.
- **Tier first, then score** (rejected for now): ranks evidence types we can't confidently order.
