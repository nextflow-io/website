# Design

How nextflow.io uses colour. The palette follows the Seqera design foundations in Figma ([Seqera design foundations](https://www.figma.com/design/MBj38MxoDPSXJ4tzgicfy4/Seqera-design-foundations?node-id=2007-4)). Training will follow the same structure.

## Dark mode colours

Dark mode is turned on by `<html data-theme="dark">`. The variables live in `src/styles/dark.css`, under `:root[data-theme="dark"]`. Components read the `--dm-*` decision variables, never a hex value. The `--sq-*` variables hold the foundation primitives they point to.

Light mode is not covered here: it still uses the Tailwind palette in `tailwind.config.js`.

### Implemented

| Site variable                                                | Used for                                               | Figma decision token                 | Primitive   | Hex       |
| ------------------------------------------------------------ | ------------------------------------------------------ | ------------------------------------ | ----------- | --------- |
| `--dm-bg`                                                    | Page, header, `bg-white` sections, installer code box  | Surface/page                         | neutral/160 | `#1c1b21` |
| `--dm-subtle`, `--color-gray-100`                            | `bg-gray-100`, secondary button hover, code block body | Surface/subtle                       | neutral/150 | `#232229` |
| `--dm-surface`                                               | Dropdown menus, homepage installer box                 | Surface/raised                       | neutral/140 | `#2d2c33` |
| `--dm-footer`                                                | Footer                                                 | ⚑ none yet (proposed neutral/170)    | —           | `#141318` |
| `--dm-border`, `--color-gray-200`, `--color-brand-*-opacity` | Card outlines, dividers, header rule                   | ⚑ Border/default (proposed value)    | neutral/130 | `#3b3a42` |
| `--dm-border-strong`                                         | Secondary button outline                               | Border/default (current Figma value) | neutral/90  | `#7c7b82` |
| `--dm-text`                                                  | Body text, headings                                    | ⚑ Text/default (proposed value)      | neutral/10  | `#fafafb` |
| `--color-white`                                              | Hovered nav items, footer text                         | Text/default (current Figma value)   | White       | `#ffffff` |
| `--dm-muted`                                                 | Secondary text, bios                                   | ⚑ Text/muted (proposed value)        | neutral/70  | `#a4a4a9` |
| `--dm-link`                                                  | Links                                                  | Text/link                            | Green/500   | `#31c9ac` |
| `--dm-link-hover`                                            | Link hover                                             | —                                    | Green/300   | `#86e0ce` |
| `--focus-color`                                              | Focus rings                                            | Border/focus                         | Green/500   | `#31c9ac` |
| `--color-nextflow-500`                                       | Primary button, cookie "Accept" button                 | Action/bg                            | Green/500   | `#31c9ac` |
| `--color-nextflow-400`                                       | Primary button hover                                   | Action/bg-hover                      | Green/400   | `#56d3ba` |
| `--dm-on-action`                                             | Text on primary buttons                                | Text/on-action                       | Dark-brand  | `#201637` |
| `--dm-brand`                                                 | Announcement bar, cookie banner                        | Dark-brand                           | Dark-brand  | `#201637` |

Code blocks use Expressive Code's `dark-plus` theme, with its frame colours moved onto the neutrals in `astro.config.mjs`: body neutral/150, tab bar neutral/160, border neutral/130.

These stay as they are. They are Green primitives used directly, or alpha tints of Green/600, which the foundations have no decision token for:

- Active side-nav item: Green/300 text on Green/600 at 20%.
- Hero, cards, `bg-nextflow-100`: Green/600 at 6–20%.
- Inline code and the installer's command: Green/400.
- Installer step track: Green/900, with a Green/600 pill.

### Proposed foundation changes

These are implemented on the site as ⚑ but are not in Figma yet. They need a decision in the foundations file.

1. **neutral/170 `#141318`.** A step darker than Surface/page, for the footer. The ramp currently stops at neutral/160, which is the page itself, so a footer has nothing to sit on.
2. **Text/default → neutral/10 in dark mode.** Pure White on neutral/160 is 17.1:1 and glares in long reading. neutral/10 is 16.4:1 and easier on the eye.
3. **Text/muted → neutral/70 in dark mode.** Figma's neutral/50 (11.3:1) is too close to body text to read as secondary. neutral/70 is 6.9:1, which keeps a clear hierarchy and still passes AA on every surface, tints included.
4. **Tints from `color-mix()`, not off-ramp greens.** Where a green-tinted surface is needed, mix a ramp green into Surface/page, e.g. `color-mix(in srgb, #31c9ac 14%, #1c1b21)`, rather than adding solid colours such as `#123029` that sit outside the ramp. nextflow.io already does this with alpha tints of Green/600.

### Known issues in the Figma decision tokens

To fix in Figma:

- **Action/bg-emphasis** is Dark-brand in dark mode. On Surface/page that is 1.0:1, so the button is invisible.
- **Surface/inset** in dark mode equals Surface/page, so an inset area doesn't read as one.
- **Border/default** in dark mode is neutral/90, which is 4.1:1 on the page. That's right for control outlines but heavy for dividers and cards. Suggest neutral/130 (1.5:1) for Border/default, and keeping neutral/90 as a stronger border for controls.

### Not covered by a token

- Blue utilities (`text-blue-500`, `text-blue-700`, `bg-blue-100`) are remapped to lighter Tailwind blues. The foundations have no blue ramp.
- The `dark-plus` syntax colours are VS Code's.
- Hero grid lines are white at 8% opacity.
- The dropdown shadow is black at 50% opacity.

### Contrast

On the surfaces text sits on. WCAG AA needs 4.5:1 for text and 3:1 for meaningful borders and focus rings.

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
