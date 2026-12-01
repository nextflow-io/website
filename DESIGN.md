---
version: alpha
name: Nextflow
description: Visual identity of nextflow.io — the open-source workflow language site. Clean, technical, white-canvas layout with mint-green accents, a deep ink-violet for headings and dark surfaces, Degular display type over Inter body, and terminal-flavoured details. Light and dark themes; dark mode follows the Seqera design foundation tokens.
colors:
  primary: "#0DC09D"
  primary-light: "#86E0CE"
  primary-tint: "#E7F9F5"
  primary-tint-strong: "#CFF2EB"
  primary-wash: "#F0FBF9"
  primary-text: "#087F68"
  primary-text-strong: "#0A5B52"
  eyebrow: "#0A967B"
  focus: "#2D7971"
  ink: "#160F26"
  ink-raised: "#2D273C"
  text: "#333333"
  text-strong: "#242424"
  text-muted: "#6E7781"
  text-subtle: "#7B7B7B"
  surface: "#FFFFFF"
  surface-muted: "#F7F7F7"
  border: "#DAD9DC"
  border-strong: "#BABCBD"
  registry-blue: "#5E6FEB"
  registry-blue-strong: "#3C4ED1"
  registry-blue-tint: "#E8EBFC"
  on-dark: "#FFFFFF"
  dark-surface: "#1C1B21"
  dark-surface-subtle: "#232229"
  dark-surface-raised: "#2D2C33"
  dark-footer: "#141318"
  dark-border: "#3B3A42"
  dark-border-strong: "#7C7B82"
  dark-text: "#FAFAFB"
  dark-text-muted: "#A4A4A9"
  dark-link: "#31C9AC"
  dark-link-hover: "#86E0CE"
  dark-focus: "#31C9AC"
  dark-action: "#31C9AC"
  dark-action-hover: "#56D3BA"
  dark-on-action: "#201637"
  dark-brand: "#201637"
typography:
  display:
    fontFamily: Degular
    fontSize: 56px
    fontWeight: 400
    lineHeight: 56px
  heading-1:
    fontFamily: Degular
    fontSize: 28px
    fontWeight: 400
    lineHeight: 32px
  heading-2:
    fontFamily: Degular
    fontSize: 24px
    fontWeight: 400
    lineHeight: 32px
  heading-3:
    fontFamily: Degular
    fontSize: 18px
    fontWeight: 600
    lineHeight: 22px
  eyebrow:
    fontFamily: Menlo
    fontSize: 15px
    fontWeight: 700
    lineHeight: 22.5px
  body-lg:
    fontFamily: Inter
    fontSize: 18px
    fontWeight: 500
    lineHeight: 26px
  body:
    fontFamily: Inter
    fontSize: 16px
    fontWeight: 400
    lineHeight: 24px
  body-sm:
    fontFamily: Inter
    fontSize: 14px
    fontWeight: 400
    lineHeight: 21px
  nav:
    fontFamily: Inter
    fontSize: 15px
    fontWeight: 400
    lineHeight: 20px
  caption:
    fontFamily: Inter
    fontSize: 12px
    fontWeight: 400
    lineHeight: 18px
  code:
    fontFamily: Menlo
    fontSize: 14px
    fontWeight: 400
    lineHeight: 20px
rounded:
  none: 0px
  xs: 2px
  sm: 4px
  md: 8px
  lg: 20px
  full: 9999px
spacing:
  base: 4px
  xs: 4px
  sm: 8px
  md: 16px
  lg: 20px
  xl: 24px
  2xl: 40px
  3xl: 80px
  container: 1240px
  grid-gap: 20px
components:
  announcement-bar:
    backgroundColor: "{colors.ink}"
    textColor: "{colors.on-dark}"
    typography: "{typography.body-sm}"
    padding: 8px 15px
  hero-title:
    textColor: "{colors.ink}"
    typography: "{typography.display}"
  section-eyebrow:
    textColor: "{colors.eyebrow}"
    typography: "{typography.eyebrow}"
  section-title:
    textColor: "{colors.ink}"
    typography: "{typography.heading-1}"
  card-title:
    textColor: "{colors.text}"
    typography: "{typography.heading-2}"
  panel-label:
    textColor: "{colors.primary}"
    typography: "{typography.heading-3}"
  nav-link:
    textColor: "{colors.text}"
    typography: "{typography.nav}"
    padding: 15px 10px
  button-primary:
    backgroundColor: "{colors.primary-light}"
    textColor: "{colors.text-strong}"
    typography: "{typography.body}"
    rounded: "{rounded.sm}"
    padding: 10px 20px
  button-primary-dark:
    backgroundColor: "{colors.dark-action}"
    textColor: "{colors.dark-on-action}"
    typography: "{typography.body}"
    rounded: "{rounded.sm}"
    padding: 10px 20px
  button-secondary:
    backgroundColor: "{colors.surface-muted}"
    textColor: "{colors.text-strong}"
    typography: "{typography.body}"
    rounded: "{rounded.sm}"
    padding: 10px 20px
  button-secondary-dark:
    backgroundColor: transparent
    borderColor: "{colors.dark-border-strong}"
    textColor: "{colors.dark-text}"
    typography: "{typography.body}"
    rounded: "{rounded.sm}"
    padding: 10px 20px
  feature-card:
    backgroundColor: "{colors.surface}"
    textColor: "{colors.text}"
    rounded: "{rounded.none}"
    padding: 20px
  feature-icon:
    backgroundColor: "{colors.primary-tint-strong}"
    textColor: "{colors.primary}"
    rounded: "{rounded.sm}"
    size: 60px
  next-step-card:
    backgroundColor: "{colors.primary-wash}"
    textColor: "{colors.text}"
    rounded: "{rounded.none}"
    padding: 30px
  registry-card:
    backgroundColor: "{colors.surface}"
    textColor: "{colors.text}"
    rounded: "{rounded.none}"
    padding: 24px
  registry-card-title:
    textColor: "{colors.registry-blue}"
    typography: "{typography.body-lg}"
  tag:
    backgroundColor: "{colors.registry-blue-tint}"
    textColor: "{colors.registry-blue-strong}"
    typography: "{typography.caption}"
    rounded: "{rounded.full}"
    padding: 4px 12px
  terminal-card:
    backgroundColor: "{colors.ink}"
    textColor: "{colors.on-dark}"
    typography: "{typography.body-sm}"
    rounded: "{rounded.none}"
    padding: 24px
  terminal-card-dark:
    backgroundColor: "{colors.dark-surface-raised}"
    textColor: "{colors.dark-text}"
    typography: "{typography.body-sm}"
    rounded: "{rounded.none}"
    padding: 24px
  stepper-active:
    backgroundColor: "{colors.primary}"
    textColor: "{colors.ink}"
    typography: "{typography.body-sm}"
    rounded: "{rounded.lg}"
    padding: 8px 5px
  inline-code:
    backgroundColor: "{colors.surface-muted}"
    textColor: "{colors.primary-text-strong}"
    typography: "{typography.code}"
    rounded: "{rounded.sm}"
    padding: 2px 4px
  text-link:
    textColor: "{colors.primary-text}"
    typography: "{typography.body}"
  text-link-dark:
    textColor: "{colors.dark-link}"
    typography: "{typography.body}"
  cookie-banner:
    backgroundColor: "{colors.ink}"
    textColor: "{colors.on-dark}"
    typography: "{typography.caption}"
    rounded: "{rounded.md}"
    padding: 24px 32px
  footer-dark:
    backgroundColor: "{colors.dark-footer}"
    textColor: "{colors.on-dark}"
    typography: "{typography.caption}"
---

# Nextflow (nextflow.io) — DESIGN.md

> The light-theme values were extracted from the live homepage at https://nextflow.io/ on 2026-12-01 (computed styles at a 1485px viewport, plus screenshots). They reflect what the site renders, not the repo's source tokens. The dark-theme values come from the repo (`src/styles/dark.css`) and are mapped to the Seqera design foundations in Figma. See "Source notes" at the end before treating any value as canonical.

## Overview

Nextflow's site is a **developer-tool page for scientists**: technical, calm, and confident without being corporate. The canvas is white, the type is dark, and almost all of the colour comes from a single mint-to-teal green family. A deep ink-violet (`{colors.ink}`) does double duty as the heading colour and as the fill for "terminal" surfaces — the announcement bar, the install card, the cookie banner — so dark panels read as _code environments_ rather than decoration.

The site has a **light and a dark theme**. It follows the visitor's system setting, and a sun/moon toggle in the header overrides it. Dark mode is built on the Seqera design foundation tokens (see [Dark theme](#dark-theme) and [Design tokens](#design-tokens)), so nextflow.io, Nextflow Training and seqera.io can share one palette.

Personality cues to preserve:

- **Terminal flavour.** Section eyebrows are set in monospace and prefixed with a shell prompt (`> Features`, `> Community resources`, `> Next steps`). Install instructions live in a dark card with a copyable command.
- **Grid-paper science.** The hero and illustration panels sit on a faint mint wash with thin grid lines, like lab notebook paper. Illustrations are flat, geometric, line-icon style in green.
- **Square, honest containers.** Cards are hairline-bordered rectangles with no radius and no shadow. Rounding is reserved for small interactive things (buttons, tags, the stepper pill).
- **Quiet hierarchy.** Display headings use Degular at regular weight (400), not bold. Size and the ink colour carry hierarchy, not weight.

## Colors

The palette is one brand hue (green), one anchor dark (ink), a neutral greyscale, and a secondary blue used only for registry content.

**Green family (brand)**

- `{colors.primary}` `#0DC09D` — the Nextflow green. Logo mark, icon strokes, active stepper pill, the "Accept all cookies" button, highlighted words inside dark panels. Treat it as an _accent and fill_, never as text on white (2.3:1).
- `{colors.primary-light}` `#86E0CE` — primary button fill (with a 1px `{colors.primary}` border). Dark text sits on it at 10:1.
- `{colors.primary-tint-strong}` `#CFF2EB`, `{colors.primary-tint}` `#E7F9F5`, `{colors.primary-wash}` `#F0FBF9` — tinted surfaces: icon tiles, hero background, "Next steps" cards, illustration panels. On the live site these are rendered as the green at 20% alpha (`rgba(13,192,157,.2)`, `rgba(134,224,206,.2)`, `rgba(182,236,226,.2)`); the hex values here are those alphas flattened onto white.
- `{colors.primary-text}` `#087F68` — inline links in body copy (4.95:1 on white).
- `{colors.primary-text-strong}` `#0A5B52` — inline code text.
- `{colors.eyebrow}` `#0A967B` — monospace section eyebrows. Only 3.71:1 on white; see Do's and Don'ts.
- `{colors.focus}` `#2D7971` — focus ring colour (`--focus-color`, 3px width, 2px offset).

**Ink and neutrals**

- `{colors.ink}` `#160F26` — headings (H1/H2) and every dark surface. `{colors.ink-raised}` `#2D273C` is the slightly lighter layer inside dark panels.
- `{colors.text}` `#333333` — body text, H3 card titles, nav links. `{colors.text-strong}` `#242424` — text on buttons.
- `{colors.text-muted}` `#6E7781` and `{colors.text-subtle}` `#7B7B7B` — metadata (stars, sizes, "Updated 11 months ago", platform labels).
- `{colors.surface-muted}` `#F7F7F7` — secondary button fill, inline code background.
- `{colors.border}` `#DAD9DC` — the hairline used on every card (rendered as `rgba(69,63,81,.2)`, an ink-tinted grey). `{colors.border-strong}` `#BABCBD` — secondary button border.

**Registry blue (scoped)**

- `{colors.registry-blue}` `#5E6FEB`, `{colors.registry-blue-strong}` `#3C4ED1`, `{colors.registry-blue-tint}` `#E8EBFC` — used only inside the "Containers, tools and workflows" block for pipeline/container names and topic tags. It signals "content from the registry / Seqera ecosystem" and should not leak into general UI.

## Dark theme

Dark mode is turned on by `<html data-theme="dark">`, set before first paint by an inline script in `src/layouts/Layout.astro` (saved choice in `localStorage`, otherwise `prefers-color-scheme`). The colours live in `src/styles/dark.css` under `:root[data-theme="dark"]`:

- `--sq-*` hold the Seqera foundation **primitives** used in dark mode.
- `--dm-*` are the site's **decision variables**. Components read these, never a hex value.
- Tailwind compiles colour utilities to literal hex with `!important`, so each colour class used on the site gets its own `[data-theme="dark"]` override in `dark.css`. CSS-module components (Button, Card, Hero, SideNavigation) carry their own `:global([data-theme="dark"])` rules.
- Code blocks use Expressive Code's `dark-plus` theme, with frame colours moved onto the neutrals in `astro.config.mjs` (body neutral/150, tab bar neutral/160, border neutral/130). Syntax colours stay VS Code's.

The character of the dark theme: **neutral, slightly violet greys instead of ink-violet panels**. Ink stops being a surface colour; the page itself is now the dark environment, so "terminal" panels become raised neutral surfaces. Green stays the only accent, and gets brighter (Green/500 instead of Green/900) to keep contrast on dark.

| Site variable                                                | Used for                                               | Figma decision token     | Primitive              | Hex       |
| ------------------------------------------------------------ | ------------------------------------------------------ | ------------------------ | ---------------------- | --------- |
| `--dm-bg`                                                    | Page, header, `bg-white` sections, installer code box  | Surface/page             | neutral/160            | `#1c1b21` |
| `--dm-subtle`, `--color-gray-100`                            | `bg-gray-100`, secondary button hover, code block body | Surface/subtle           | neutral/150            | `#232229` |
| `--dm-surface`                                               | Dropdown menus, homepage installer box                 | Surface/raised           | neutral/140            | `#2d2c33` |
| `--dm-footer`                                                | Footer                                                 | ⚑ none yet               | ⚑ neutral/170 proposed | `#141318` |
| `--dm-border`, `--color-gray-200`, `--color-brand-*-opacity` | Card outlines, dividers, header rule                   | ⚑ Border/default         | neutral/130            | `#3b3a42` |
| `--dm-border-strong`                                         | Secondary button outline                               | Border/default (current) | neutral/90             | `#7c7b82` |
| `--dm-text`                                                  | Body text, headings                                    | ⚑ Text/default           | neutral/10             | `#fafafb` |
| `--color-white`                                              | Hovered nav items, footer text                         | Text/default (current)   | White                  | `#ffffff` |
| `--dm-muted`                                                 | Secondary text, bios                                   | ⚑ Text/muted             | neutral/70             | `#a4a4a9` |
| `--dm-link`                                                  | Links                                                  | Text/link                | Green/500              | `#31c9ac` |
| `--dm-link-hover`                                            | Link hover                                             | —                        | Green/300              | `#86e0ce` |
| `--focus-color`                                              | Focus rings                                            | Border/focus             | Green/500              | `#31c9ac` |
| `--color-nextflow-500`                                       | Primary button, cookie "Accept" button                 | Action/bg                | Green/500              | `#31c9ac` |
| `--color-nextflow-400`                                       | Primary button hover                                   | Action/bg-hover          | Green/400              | `#56d3ba` |
| `--dm-on-action`                                             | Text on primary buttons                                | Text/on-action           | Dark-brand             | `#201637` |
| `--dm-brand`                                                 | Announcement bar, cookie banner                        | Dark-brand               | Dark-brand             | `#201637` |

⚑ = implemented on the site but not (yet) the value in Figma. See [Proposed foundation changes](#proposed-foundation-changes).

These stay as they are in dark mode. They are Green primitives used directly, or alpha tints of Green/600, which the foundations have no decision token for:

- Active side-nav item: Green/300 text on Green/600 at 20%.
- Hero, cards, `bg-nextflow-100`, `--nextflow-light-green`: Green/600 at 6–20%.
- Inline code and the installer's command: Green/400.
- Installer step track: Green/900, with a Green/600 pill.

**Components in dark mode**

- **Announcement bar** — Dark-brand strip with a 1px neutral/130 edge so it doesn't melt into the page.
- **Nav** — neutral/160 bar, neutral/10 links, White on hover. Dropdowns are Surface/raised with a neutral/130 border and a `0 4px 15px rgba(0,0,0,.5)` shadow.
- **Primary button** — Green/500 fill and border, Dark-brand text; hover Green/400.
- **Secondary button** — transparent, neutral/90 outline (4.1:1, so it reads as a control), neutral/150 on hover.
- **Feature / next-step cards** — neutral/130 hairline; next-step cards keep a Green/600 6% tint.
- **Terminal / install card** — Surface/raised instead of ink, neutral/160 command field, Green/400 command.
- **Cookie banner** — Dark-brand, with the Accept button on Green/500 + Dark-brand text (8.2:1 instead of white on green at 2.3:1). See the open question below.
- **Footer** — neutral/170, a step darker than the page.
- **Logos** — swap to the white variants (`nextflow_darkbg.svg`, `Logo_Seqera_white.svg`).

**Open question: cookie banner.** In dark mode a Dark-brand panel floating over a neutral page reads as off-palette; it is the only purple on screen besides the announcement bar. It is a pop-over, so the recommendation is to treat it as one: Surface/raised + Border/muted + a soft shadow, keeping the green Accept button. Three options are laid out side by side in Figma (A: Dark-brand, today; B: Surface/raised, recommended; C: Surface/brand).

## Design tokens

nextflow.io colours are moving onto the **Seqera design foundations** ([Figma](https://www.figma.com/design/MBj38MxoDPSXJ4tzgicfy4/Seqera-design-foundations?node-id=2007-4)). The structure has three layers, each a Figma variable collection:

1. **`Seqera/Primitives`** — the raw ramps: Green 100–1100, neutral 10–160, Red, Yellow, Functional-Green, White, Dark-brand. No meaning, just values.
2. **`Seqera/Decision Colors`** (Light / Dark modes) — shared roles that alias primitives: `Surface/page`, `Surface/subtle`, `Surface/raised`, `Surface/brand`, `Text/default`, `Text/muted`, `Text/link`, `Border/default`, `Border/focus`, `Action/bg`, `Text/on-action`, `Success/*`, `Warning/*`, `Error/*`, …
3. **`Sites/<site>`** (Light / Dark modes) — one small collection per website, holding only the roles no decision token covers. Everything else binds straight to Decision Colors. Adding a new website means adding one more `Sites/<name>` collection.

`Sites/nextflow.io` currently holds: `banner/bg`, `banner/text`, `footer/bg`, `footer/text`, `footer/divider`, `hero/bg`, `card/tint`, `nav/active-bg`, `nav/active-text`, `installer/bg`, `installer/text`, `installer/title`, `installer/track`, `cookie/bg`, `cookie/text`, `cookie/border`. Each variable's description in Figma says why it isn't a decision token.

The [UI exploration page](https://www.figma.com/design/MBj38MxoDPSXJ4tzgicfy4/Seqera-design-foundations?node-id=3031-69) rebuilds three nextflow.io pages (Home, Basic pipeline, Ambassador program) and three Training pages from components bound to these variables. A Light row and a Dark row show the same instances with different modes, so editing a token or component updates every frame.

**Light theme → tokens (not implemented yet).** Light mode still uses the Tailwind palette in `tailwind.config.js`. This is how the observed light colours would map, and what would change:

| Light colour                                     | Nearest decision token   | Token value           | Change                              |
| ------------------------------------------------ | ------------------------ | --------------------- | ----------------------------------- |
| `{colors.surface}` `#FFFFFF`                     | Surface/page             | White                 | none                                |
| `{colors.surface-muted}` `#F7F7F7`               | Surface/subtle           | neutral/10 `#fafafb`  | slightly lighter                    |
| `{colors.primary-tint}` `#E7F9F5`                | Surface/brand            | Green/100 `#e2f7f3`   | solid instead of alpha              |
| `{colors.ink}` `#160F26`                         | Text/default, Dark-brand | Dark-brand `#201637`  | slightly lighter violet             |
| `{colors.text}` `#333333`                        | Text/default             | Dark-brand `#201637`  | body text becomes ink, not grey     |
| `{colors.text-muted}` `#6E7781`                  | Text/muted               | neutral/110 `#53525b` | darker, violet-grey instead of blue |
| `{colors.primary-text}` `#087F68`                | Text/link                | Green/1000 `#065647`  | darker link                         |
| `{colors.eyebrow}` `#0A967B`                     | Action/accent            | Green/800 `#0a967b`   | none (still 3.7:1)                  |
| `{colors.focus}` `#2D7971`                       | Border/focus             | Green/1000 `#065647`  | on-ramp                             |
| `{colors.border}` `#DAD9DC`                      | Border/default           | neutral/40 `#dddce0`  | near-identical                      |
| `{colors.border-strong}` `#BABCBD`               | Border/hover             | neutral/60 `#bdbcc0`  | near-identical                      |
| `{colors.primary-light}` `#86E0CE` (button fill) | Action/bg                | Green/500 `#31c9ac`   | stronger primary button             |
| `{colors.ink-raised}` `#2D273C`                  | —                        | —                     | no token; off-ramp                  |
| `{colors.registry-blue}` family                  | —                        | —                     | no blue ramp in the foundations     |

## Typography

Two families plus a monospace:

- **Degular** (OH no Type Co., licensed) for all headings. Always weight 400 except the small 600 label in the install card. Headings are set tight: the display H1 runs at line-height 1.0 (56/56), section titles at 28/32.
- **Inter** for everything else — body, nav, buttons, metadata. Stack: `Inter, -apple-system, system-ui, "Segoe UI", Roboto, Helvetica, Arial, sans-serif`.
- **Menlo** (`Menlo, Monaco, Consolas, "Courier New", monospace`) for eyebrows, commands and code. Inline code computes to `SFMono-Regular` first on macOS.

Scale as observed:

| Token       | Family  | Size / line-height | Weight | Use                                                              |
| ----------- | ------- | ------------------ | ------ | ---------------------------------------------------------------- |
| `display`   | Degular | 56 / 56            | 400    | Hero H1, ink colour                                              |
| `heading-1` | Degular | 28 / 32            | 400    | Section titles, ink colour, centred                              |
| `heading-2` | Degular | 24 / 32            | 400    | Feature-card and promo-card titles, `{colors.text}`              |
| `heading-3` | Degular | 18 / 22            | 600    | Small panel labels (e.g. "Check prerequisites", in green on ink) |
| `eyebrow`   | Menlo   | 15 / 22.5          | 700    | `> Section name` above every section title                       |
| `body-lg`   | Inter   | 18 / 26            | 500    | Registry card titles                                             |
| `body`      | Inter   | 16 / 24            | 400    | Paragraphs, buttons (hero intro uses 16 / 26.4)                  |
| `body-sm`   | Inter   | 14 / 21            | 400    | Card descriptions, metadata, announcement bar                    |
| `nav`       | Inter   | 15 / 20            | 400    | Top navigation                                                   |
| `caption`   | Inter   | 12 / 18            | 400    | Tags, cookie banner, fine print                                  |
| `code`      | Menlo   | 14 / 20            | 400    | Commands, inline code                                            |

Letter-spacing is normal almost everywhere; a few headings carry +0.02em (`0.56px` at 28px). No uppercase transforms — the terminal prompt does the job an all-caps eyebrow would do elsewhere.

Typography is the same in both themes. Degular can't be loaded by Figma plugins, so the Figma exploration frames use Archivo (the fallback the foundations' mobile text styles already use).

## Layout

- **Container:** 1240px max width with 15px side padding; content blocks land around 1196–1250px wide.
- **Grid:** 3-column card grids of 392px columns with a **20px gap**; 2-column grids for registry and promo cards. Columns stack on mobile.
- **Spacing base:** 4px (`--spacing: .25rem`, Tailwind v4). Common steps: 8, 16, 20, 24, 40, 80.
- **Card padding:** 20px (feature cards), 24px (registry cards), ~30px (next-step cards).
- **Section rhythm:** generous vertical space between sections (~80px); each section opens with eyebrow → centred Degular title → content grid → optional "Action →" text links centred under each column.
- **Header:** a 37px ink announcement bar on top, then a white nav with the logo left, links centred, theme toggle and GitHub icon right, separated from content by a 1px hairline.
- **Hero:** two columns — headline, intro and two buttons on the left; the dark install/stepper card on the right — all on the mint grid-paper wash.

## Elevation & Depth

The site is **flat**. Depth comes from borders and tone, not shadows.

- Cards: 1px `{colors.border}` hairline, no shadow.
- Tinted cards (next steps) have no border at all — the mint wash is the boundary.
- Dark ink panels create the strongest separation and are the closest thing to "raised" surfaces.
- Only two shadows exist in light mode, both on small floating UI: `0 4px 6px rgba(0,0,0,.1)` and `0 1px 2px rgba(0,0,0,.06)`. Don't introduce larger or coloured shadows.

In dark mode, depth comes from **stepping through the neutral ramp**: footer neutral/170 → page neutral/160 → subtle neutral/150 → raised neutral/140. Shadows barely show on dark, so floating UI (dropdowns, and the cookie banner if option B is adopted) uses a stronger black shadow (`rgba(0,0,0,.5)`) plus a neutral/130 border.

## Shapes

- `{rounded.none}` 0 — all content cards, terminal card, section panels. Rectangles are the default.
- `{rounded.xs}` 2px — hairline details (promo cards render ~1.25px).
- `{rounded.sm}` 4px — buttons, icon tiles, inline code. The most common radius.
- `{rounded.md}` 8px — cookie banner and its buttons.
- `{rounded.lg}` 20px — the stepper track and active step pill.
- `{rounded.full}` — topic tags.

Icons are 1.5px-ish line drawings in `{colors.primary}`, sitting in 60px square `{colors.primary-tint-strong}` tiles with 4px corners. The logo is a green "X"-like crossed mark plus a lowercase "nextflow" wordmark; in dark mode the wordmark switches to white.

## Components

- **Announcement bar** — full-width ink strip, centred white 14px text, bold product name, white "Learn more →" link.
- **Nav** — plain text links in `{colors.text}`, chevrons on dropdowns, no pill or underline for the active state in the default view. A sun/moon **theme toggle** sits before the GitHub icon; on mobile it is a "Toggle dark mode" menu item.
- **Primary button** — `{colors.primary-light}` fill, 1px `{colors.primary}` border, dark text, 4px radius, 10×20 padding. **Secondary button** — `{colors.surface-muted}` fill, 1px `{colors.border-strong}` border, same geometry. Buttons sit side by side with a small gap.
- **Feature card** — square-cornered, hairline border, 20px padding; green icon tile → Degular 24px title → Inter body with green inline links.
- **Registry card** — square, hairline, 24px padding; small icon + blue title, 14px description, pill tags (`+ N more` as plain text), then a muted metadata row separated by `•` bullets.
- **Promo card** — illustration panel on mint grid paper on top, then a 20px-padded body with Degular title, description, and a text link ending in `→`.
- **Next-step card** — borderless `{colors.primary-wash}` block with a larger Degular title, short body and "Get Started →".
- **Terminal / install card** — ink panel with a green line icon and label, white copy, a light command field with a copy button, and a 3-step pill stepper (active step filled `{colors.primary}`). It is a dark surface inside a light page: in Figma it is built by forcing the Dark mode on that frame rather than with separate "inverse" tokens.
- **Side navigation** (examples, about, ambassadors) — left hairline, items with a `--nextflow-light-green` active background and a 3px green left edge.
- **Code block** — Expressive Code frame with a file tab; `light-plus` / `dark-plus` syntax themes.
- **Text link with arrow** — `{colors.text}` or white label followed by `→`; used as the main secondary CTA pattern.
- **Inline code** — `{colors.surface-muted}` background, dark teal text, 4px radius.
- **Cookie banner** — floating ink panel with 8px radius, an outlined "Essential only" button and a green-filled "Accept all cookies" button.

See [Dark theme](#dark-theme) for how each one changes in dark mode.

## Proposed foundation changes

Implemented on the site as ⚑ but not in Figma yet. They need a decision in the foundations file.

1. **neutral/170 `#141318`.** A step darker than Surface/page, for the footer. The ramp currently stops at neutral/160, which is the page itself, so a footer has nothing to sit on. Training's footer (`#17191e` today) would use it too.
2. **Text/default → neutral/10 in dark mode.** Pure White on neutral/160 is 17.1:1 and glares in long reading. neutral/10 is 16.4:1 and easier on the eye.
3. **Text/muted → neutral/70 in dark mode.** Figma's neutral/50 (11.3:1) is too close to body text to read as secondary. neutral/70 is 6.9:1, which keeps a clear hierarchy and still passes AA on every surface, tints included.
4. **Border/default → neutral/130 in dark mode**, keeping neutral/90 as a stronger border for controls (see below).
5. **Tints from `color-mix()` or alpha, not off-ramp greens.** Where a green-tinted surface is needed, mix a ramp green into Surface/page, e.g. `color-mix(in srgb, #31c9ac 14%, #1c1b21)`, rather than adding solid colours such as `#123029` that sit outside the ramp. nextflow.io already does this with alpha tints of Green/600.

## Known issues in the Figma decision tokens

To fix in Figma:

- **Action/bg-emphasis** is Dark-brand in dark mode. On Surface/page that is 1.0:1, so the button is invisible.
- **Surface/inset** in dark mode equals Surface/page, so an inset area doesn't read as one.
- **Border/default** in dark mode is neutral/90, which is 4.1:1 on the page. That's right for control outlines but heavy for dividers and cards. Suggest neutral/130 (1.5:1) for Border/default, and keeping neutral/90 as a stronger border for controls.
- **Success / Warning / Error surfaces** in dark mode (Functional-Green/1000, Yellow/1000, Red/1000) are very saturated next to neutral/160; Training's admonitions look heavy. Suggest a tint of the ramp over Surface/page instead.
- **No Info / brand-tint role.** Training's note admonition and nextflow.io's active nav need a green-tinted surface, and Surface/brand (Green/1000 in dark) is too heavy. Both live in `Sites/*` for now; an `Info/*` group in Decision Colors would cover them.

## Not covered by a token

- Blue utilities (`text-blue-500`, `text-blue-700`, `bg-blue-100`) are remapped to lighter Tailwind blues in dark mode. The foundations have no blue ramp, so `{colors.registry-blue}` has no token in either theme.
- `{colors.ink-raised}` `#2D273C` is off-ramp.
- The `dark-plus` / `light-plus` syntax colours are VS Code's.
- Hero grid lines are white at 8% opacity in dark mode.
- The dropdown shadow is black at 50% opacity in dark mode.

## Contrast

WCAG AA needs 4.5:1 for text and 3:1 for meaningful borders and focus rings.

**Dark mode**, on the surfaces text sits on:

| Text             | Page `#1c1b21` | Subtle `#232229` | Raised `#2d2c33` | Active nav tint `#193c3a` |
| ---------------- | -------------- | ---------------- | ---------------- | ------------------------- |
| Body neutral/10  | 16.4           | 15.1             | 13.2             | 11.5                      |
| Muted neutral/70 | 6.9            | 6.4              | 5.6              | 4.8                       |
| Link Green/500   | 8.2            | 7.6              | 6.6              | 5.8                       |

| Pair                                        | Ratio                   |
| ------------------------------------------- | ----------------------- |
| Dark-brand on Green/500 (primary button)    | 8.2:1                   |
| White on Dark-brand (announcement bar)      | 17.1:1                  |
| White on neutral/170 (footer)               | 18.5:1                  |
| Focus ring Green/500 on page                | 8.2:1                   |
| Secondary button outline neutral/90 on page | 4.1:1                   |
| Decorative border neutral/130 on page       | 1.5:1 (decorative only) |

**Light mode** problem pairs are listed under Do's and Don'ts (white on `{colors.primary}`, `{colors.eyebrow}`, `{colors.text-subtle}`).

## Do's and Don'ts

**Do**

- Keep the canvas white and let green be the only brand colour; use tints of it for surfaces.
- Use `{colors.ink}` for headings and for any panel that represents code, commands or a terminal.
- Open sections with a monospace `> Eyebrow` followed by a regular-weight Degular title.
- Keep content cards square with a 1px hairline; save radius for interactive controls.
- Use `{colors.primary-text}` (`#087F68`) — not the brand green — for green text on white.
- Use flat, geometric line illustration in green on grid-paper backgrounds.
- In dark mode, read colours from the `--dm-*` variables and add new ones to `dark.css` with the token they map to. Don't hard-code hex in components.
- In dark mode, use Green/500 for links and actions, with Dark-brand text on green fills.

**Don't**

- Don't set Degular in bold for headings; hierarchy comes from size and colour.
- Don't put white text on `{colors.primary}` (2.3:1, fails WCAG). The live cookie button still does this in light mode (fixed in dark mode); use `{colors.ink}` text on green instead (8:1), as the stepper does.
- Don't use `{colors.eyebrow}` for text smaller than 18.66px bold without accepting 3.71:1 — it fails AA for normal text. `{colors.primary-text}` passes.
- Don't use `{colors.text-subtle}` (#7B7B7B, 4.23:1) for anything a user needs to read; prefer `{colors.text-muted}` (4.55:1).
- Don't use registry blue outside registry/pipeline/container content.
- Don't add drop shadows, gradients-as-decoration, or rounded cards — that pushes the site toward generic SaaS.
- Don't use ink-violet as a surface in dark mode except for the announcement bar (and the cookie banner, pending the decision above); dark surfaces are neutrals.
- Don't use neutral/110 or lighter-than-neutral/90 greys for text in dark mode — they are for borders and decoration only.

## Source notes

- Light-theme values are computed styles from the rendered homepage, so they include Tailwind defaults and one-off overrides. Repo source (`tailwind.config.js`, component CSS) should win where they disagree.
- Dark-theme values come from `src/styles/dark.css`, `src/components/Button/styles.module.css` and `astro.config.mjs`, and match the Figma primitives.
- `src/styles/main.css` declares `--nextflow-green: #4db6ac` and `--nextflow-light-green: #e0f7f5`. `--nextflow-light-green` **is** used (dropdown item hover, active side-nav item, focus background), but not on the homepage at rest. `--nextflow-green` is not; `text-nextflow-green` on `src/pages/examples.astro` matches no Tailwind colour and renders nothing. The visible brand green is `#0DC09D`.
- Only the homepage was inspected for light values. Example, about and ambassador pages add a side navigation and code blocks (covered above); blog and training pages may use extra patterns (tables, admonitions) not covered here. Training's patterns are in the Figma exploration page.
