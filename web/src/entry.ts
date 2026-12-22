// Load one shell per page so classic Ant Design styles never leak into the studio.
if (new URLSearchParams(location.search).has('classic')) void import('./main');
else void import('./studio/Studio');
