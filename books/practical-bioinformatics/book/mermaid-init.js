// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

(() => {
    const darkThemes = ['ayu', 'navy', 'coal'];
    const lightThemes = ['light', 'rust'];

    const classList = document.getElementsByTagName('html')[0].classList;

    let lastThemeWasLight = true;
    for (const cssClass of classList) {
        if (darkThemes.includes(cssClass)) {
            lastThemeWasLight = false;
            break;
        }
    }

    const theme = lastThemeWasLight ? 'default' : 'dark';
    mermaid.initialize({ startOnLoad: true, theme });

    // Simplest way to make mermaid re-render the diagrams in the new theme is via refreshing the page

    // mdBook 0.5 names the theme buttons `mdbook-theme-ayu`; earlier versions
    // used `ayu`. A page with no such button (the print view) is left alone
    // rather than stopping this script with an error.
    const themeButton = (theme) =>
        document.getElementById('mdbook-theme-' + theme) || document.getElementById(theme);

    const reloadWhen = (themes, shouldReload) => {
        for (const theme of themes) {
            const button = themeButton(theme);
            if (!button) continue;
            button.addEventListener('click', () => {
                if (shouldReload()) {
                    window.location.reload();
                }
            });
        }
    };

    reloadWhen(darkThemes, () => lastThemeWasLight);
    reloadWhen(lightThemes, () => !lastThemeWasLight);
})();
