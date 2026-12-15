import * as React from 'react';
import { ThemeProvider } from '@material-ui/core/styles';

import GnomonNav from './gnomon-nav';
import GnomonMain from './gnomon-main';
import NamesCreate from './components/names-create/names-create';
import DecomposeIdentifier from './components/decompose-identifier';
import ComposeIdentifier from './components/compose-identifier';
import NamesBrowse from './components/names-browse/names-browse';
import RuleEditor from './components/rule-editor';
import RootView from 'etna-js/components/RootView';

import { findRoute, setRoutes } from 'etna-js/dispatchers/router';

import { createEtnaTheme } from 'etna-js/style/theme';

export const theme = createEtnaTheme('#333', '#999');

const ROUTES = [
  {
    template: '',
    component: RootView
  },
  {
    template: ':project_name/',
    component: RuleEditor
  },
  {
    template: ':project_name/identify/*identifier',
    component: DecomposeIdentifier
  },
  {
    template: ':project_name/create',
    component: NamesCreate
  },
  {
    template: ':project_name/create/:rule_name',
    component: ComposeIdentifier
  },
  {
    template: ':project_name/browse',
    component: NamesBrowse
  },
  {
    template: ':project_name/rules',
    component: RuleEditor
  }
];

setRoutes(ROUTES);

const Invalid = () => <div>Path invalid</div>;

const GnomonUI = () => {
  let { route, params } = findRoute({ path: window.location.pathname }, ROUTES);
  let Component = route ? route.component : Invalid;

  return (
    <ThemeProvider theme={theme}>
      <div id='gnomon-group'>
        <GnomonNav {...params}/>
        <Component {...params} />
      </div>
    </ThemeProvider>
  );
};

export default GnomonUI;
