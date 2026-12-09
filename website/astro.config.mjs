// @ts-check
import { defineConfig } from 'astro/config';
import starlight from '@astrojs/starlight';
import remarkGfm from 'remark-gfm';

// GitHub Pages: site + base. The site is meant for
// https://combine-lab.github.io/spearfish/ (not deployed yet).
export default defineConfig({
  site: 'https://combine-lab.github.io',
  base: '/spearfish',
  // GitHub-Flavored Markdown is applied to `.md` by default but not to `.mdx`;
  // add remark-gfm explicitly so tables in the `.mdx` pages render.
  markdown: {
    remarkPlugins: [remarkGfm],
  },
  integrations: [
    starlight({
      title: 'spearfish',
      description:
        'spearfish: fast mapping of long reads. RNA-seq reads unspliced to a transcriptome (delta mapping) or spliced to a genome, and genomic DNA reads to a genome.',
      logo: {
        light: './src/assets/spearfish-logo.svg',
        dark: './src/assets/spearfish-logo-dark.svg',
        alt: 'spearfish',
      },
      social: [
        {
          icon: 'github',
          label: 'GitHub',
          href: 'https://github.com/COMBINE-lab/spearfish',
        },
      ],
      editLink: {
        baseUrl: 'https://github.com/COMBINE-lab/spearfish/edit/main/website/',
      },
      sidebar: [
        {
          label: 'Getting started',
          items: [
            { label: 'Introduction', slug: 'getting-started/introduction' },
            { label: 'Installation', slug: 'getting-started/installation' },
            { label: 'Choosing a mode', slug: 'getting-started/modes' },
          ],
        },
        {
          label: 'Transcriptome mapping (unspliced)',
          items: [
            { label: 'Quick start', slug: 'getting-started/quick-start' },
            { label: 'Building an index', slug: 'guide/indexing' },
            { label: 'Mapping reads', slug: 'guide/mapping' },
            { label: 'Output format', slug: 'guide/output' },
            { label: 'Quantification', slug: 'guide/quantification' },
          ],
        },
        {
          label: 'Genome mapping (spliced)',
          items: [
            { label: 'Overview', slug: 'guide/genome' },
            { label: 'Quick start', slug: 'guide/genome-quick-start' },
            { label: 'Building a genome index', slug: 'guide/genome-indexing' },
            { label: 'Mapping reads', slug: 'guide/genome-mapping' },
            { label: 'Output format', slug: 'guide/genome-output' },
            { label: 'Options reference', slug: 'guide/genome-options' },
            { label: 'Tuning the thresholds', slug: 'guide/genome-tuning' },
            { label: 'Quantification', slug: 'guide/genome-quantification' },
          ],
        },
        {
          label: 'Genomic DNA mapping',
          items: [{ label: 'Mapping DNA reads', slug: 'guide/dna-mapping' }],
        },
        {
          label: 'Library and Python',
          items: [{ label: 'Using the library', slug: 'guide/library' }],
        },
        {
          label: 'How it works',
          items: [
            { label: 'Delta mapping', slug: 'concepts/delta-mapping' },
            { label: 'Mapping and quantification scores', slug: 'concepts/scores' },
            { label: 'Inside spearfish', slug: 'concepts/inside' },
            { label: 'Spliced mapping', slug: 'concepts/spliced-mapping' },
          ],
        },
        {
          label: 'About',
          items: [
            { label: 'Citation', slug: 'about/citation' },
            { label: 'License', slug: 'about/license' },
          ],
        },
      ],
    }),
  ],
});
